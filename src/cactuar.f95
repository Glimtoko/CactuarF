program cactuarF
use iso_fortran_env, only: int32, int64, real64, error_unit
use riemann, only: &
    riemann_iterative, riemann_PVRS1, &
    riemann_PVRS2, riemann_TRRS, riemann_TSRS, &
    riemann_API

use flux_functions, only: get_flux_from_sample
use text_output, only: do_text_output
use abort_mod, only: abort

implicit none (type, external)

integer(kind=int32) :: ncells = 300 ! Number of cells in problem
real(kind=real64) :: L = 1.0_real64   ! Length of domain
real(kind=real64) :: x0 = 0.5_real64  ! Position of interface/membrane
real(kind=real64) :: gamma = 1.4_real64 ! EoS parameter, ratio of specific heats
real(kind=real64) :: dtmax = 0.1_real64
integer(kind=int32) :: solver = 5
real(kind=real64) :: CFL = 0.6_real64 ! CFL parameter (0 < CFL <= 1.0)
character(len=:), allocatable :: input_file
character(len=256) :: io_message
integer :: input_length

integer(kind=int32) :: control = 60

! Mesh data
integer :: image, images, cells_per_image, extra_cells, cell_offset
integer :: local_cells[*]
integer :: left_cells, max_cells
integer :: bad_cell
real(kind=real64) :: x

! Conserved quantities
real(kind=real64), allocatable :: density(:)[:]
real(kind=real64), allocatable :: momentum(:)[:]
real(kind=real64), allocatable :: energy(:)[:]

! Primitive quantities
real(kind=real64), allocatable :: pressure(:)[:]
real(kind=real64), allocatable :: velocity(:)[:]

! Fluxes
real(kind=real64), dimension(:), allocatable :: density_f
real(kind=real64), dimension(:), allocatable :: momentum_f
real(kind=real64), dimension(:), allocatable :: energy_f

! Other lengths etc.
real(kind=real64) :: dx     ! Cell size
real(kind=real64) :: ein    ! Internal energy for energy calculation
integer(kind=int32) :: i    ! General loop parameters

! Used in main loop
real(kind=real64) :: t      ! Current time
real(kind=real64) :: a      ! Sound speed
real(kind=real64) :: S      ! Characteristic wave speed
real(kind=real64) :: dt     ! Timestep from CFL condition
real(kind=real64) :: dtdx   ! dt/dx, used in Godunov update
integer(kind=int32) :: step ! Current step

integer(kind=int32) :: status   ! Command argument status

! Runtime
integer(kind=int64) :: time1, time2, clock_rate

! Problem setup
real(kind=real64) :: rhoL, uL, PL       ! Left hand state
real(kind=real64) :: rhoR, uR, PR       ! Right hand state
real(kind=real64) :: t_end              ! End time
real(kind=real64) :: xupper             ! Cell boundary. Used in setup

procedure(riemann_API), pointer :: model

namelist /input/ncells, L, x0, gamma, dtmax, solver, CFL

image = this_image()
images = num_images()

if (image == 1) then
    write(*,'("         \ | /        ")')
    write(*,'("         /¯¯¯\        ")')
    write(*,'(" /¯\    | o o |       ")')
    write(*,'(" |  |   |  0  |       _________                __                    ___________")')
    write(*,'(" |  |___|     |___    \_   ___ \_____    _____/  |_ __ _______ ______\_   _____/")')
    write(*,'(" \_____       ___ \   /    \  \/\__  \ _/ ___\   __\  |  \__  \\_  __ \    __)  ")')
    write(*,'("        |     |  | |  \     \____/ __ \\  \___|  | |  |  // __ \|  | \/     \   ")')
    write(*,'("    /¯¯¯      |   \/   \______  (____  /\___  >__| |____/(____  /__|  \___  /   ")')
    write(*,'("    |  |¯¯¯|  |               \/     \/     \/                \/          \/  ")')
    write(*,'("    |  |   |  |____   ")')
    write(*,'("    \_/     \______)  ")')

    write(*,'("Coarray images: ",i0)') images

    ! Read the input once and broadcast the validated configuration.
    if (command_argument_count() > 0) then
        call get_command_argument(1, length=input_length, status=status)
        if (status /= 0) call abort("Cannot determine input filename")

        allocate(character(len=input_length) :: input_file)
        call get_command_argument(1, value=input_file, status=status)
        if (status /= 0) call abort("Cannot read input filename")

        open(unit=control, file=input_file, status='old', action='read', iostat=status, iomsg=io_message)
        if (status /= 0) call abort(trim(io_message))

        read(control, nml=input, iostat=status, iomsg=io_message)
        if (status /= 0) call abort(trim(io_message))
        
        close(control)
    else
        write(*,'("Using default setup")')
    end if

    write(*, nml=input)
    if (ncells < images) call abort("The mesh must have at least one cell per image")
    if (solver < 1 .or. solver > 5) call abort("Invalid value for SOLVER")
    if (CFL <= 0.0 .or. CFL > 1.0) then
        call abort("CFL must be in the range 0 < CFL <= 1")
    else if (CFL > 0.7) then
        write(*,'("Warning, CFL greater than 0.7 is likely to lead to an")')
        write(*,'("unstable solution.")')
    end if
end if
call co_broadcast(ncells, source_image=1)
call co_broadcast(L, source_image=1)
call co_broadcast(x0, source_image=1)
call co_broadcast(gamma, source_image=1)
call co_broadcast(dtmax, source_image=1)
call co_broadcast(solver, source_image=1)
call co_broadcast(CFL, source_image=1)

! Set Riemann solver
select case(solver)
    case(1)
        if (image == 1) write(*,'("Using iterative Riemann solver")')
        model => riemann_iterative
    case(2)
        if (image == 1) write(*,'("Using PVRS solver (first form)")')
        model => riemann_PVRS1
    case(3)
        if (image == 1) write(*,'("Using PVRS solver (second form)")')
        model => riemann_PVRS2
    case(4)
        if (image == 1) write(*,'("Using TSRS solver")')
        model => riemann_TSRS
    case(5)
        if (image == 1) write(*,'("Using TRRS solver")')
        model => riemann_TRRS
end select

! The first extra_cells images each own one additional cell. Coarray
! allocations have the same bounds everywhere, including the halo slots.
cells_per_image = ncells / images
extra_cells = mod(ncells, images)
local_cells = cells_per_image + merge(1, 0, image <= extra_cells)
cell_offset = (image - 1) * cells_per_image + min(image - 1, extra_cells)
left_cells = cells_per_image + merge(1, 0, image - 1 <= extra_cells)
max_cells = cells_per_image + merge(1, 0, extra_cells > 0)
allocate(density(0:max_cells+1)[*], momentum(0:max_cells+1)[*], energy(0:max_cells+1)[*], &
         pressure(0:max_cells+1)[*], velocity(0:max_cells+1)[*])
allocate(density_f(local_cells+1), momentum_f(local_cells+1), energy_f(local_cells+1))

! Initial test - set Sod problem
uL = 0.0
uR = 0.0
rhoL = 1.0
rhoR = 0.125
PL = 1.0
PR = 0.1
t_end = 0.25

! Set cell size (uniform mesh)
dx = L/ncells
if (image == 1) write(*,'(/"Total number of cells = ",i6," => cell size = ",f13.9,"cm")') ncells, dx

! Set initial density and pressure fields using global mesh coordinates.
do i = 1, local_cells
    x = (cell_offset + i - 0.5) * dx
    xupper = x + dx/2.0
    if (xupper <= x0) then
        density(i) = rhoL
        momentum(i) = rhoL*uL
        pressure(i) = PL
        velocity(i) = uL
    else
        density(i) = rhoR
        momentum(i) = rhoR*uR
        pressure(i) = PR
        velocity(i) = uR
    end if
    ein = pressure(i)/((gamma - 1.0)*density(i))
    energy(i) = density(i)*(0.5*velocity(i)*velocity(i) + ein)
end do


! Keep the initial transmissive state at the two physical boundaries.
if (image == 1) then
    density(0) = density(1)
    pressure(0) = pressure(1)
    velocity(0) = velocity(1)
end if
if (image == images) then
    density(local_cells+1) = density(local_cells)
    pressure(local_cells+1) = pressure(local_cells)
    velocity(local_cells+1) = velocity(local_cells)
end if

t = 0.0
step = 0
if (image == 1) call system_clock(time1, clock_rate)
do while (.true.)
    ! Publish the updated cells, then fetch the primitive state for interface fluxes.
    sync all
    if (image > 1) then
        density(0) = density(left_cells)[image-1]
        pressure(0) = pressure(left_cells)[image-1]
        velocity(0) = velocity(left_cells)[image-1]
    end if
    if (image < images) then
        density(local_cells+1) = density(1)[image+1]
        pressure(local_cells+1) = pressure(1)[image+1]
        velocity(local_cells+1) = velocity(1)[image+1]
    end if
    sync all

    step = step + 1
    S = 0.0
    do i = 1, local_cells + merge(1, 0, image == images)
        a = sqrt((gamma*pressure(i))/density(i))
        S = max(S, a + velocity(i))
    end do

    call co_max(S)
    dt = min(dtmax, cfl*dx/S)

    if (dt <= 0.0 .and. image == 1) call abort("Timestep must be positive")
    if (image == 1) write(*,'("Step: ",i6,", t:",es13.6,", dt:",es13.6)') step, t, dt

    ! Get fluxes - need to include right-hand boundary cell
    do i = 1, local_cells+1
        call get_flux_from_sample( &
            velocity(i-1), density(i-1), pressure(i-1), &
            velocity(i), density(i), pressure(i), gamma, model, &
            density_f(i), momentum_f(i), energy_f(i) &
        )
    end do

    dtdx = dt/dx

    ! Perform Godunov update
    bad_cell = huge(bad_cell)
    do i = 1, local_cells
        ! Conservative update
        density(i) = density(i) + dtdx*(density_f(i) - density_f(i+1))
        momentum(i) = momentum(i) + dtdx*(momentum_f(i) - momentum_f(i+1))
        energy(i) = energy(i) + dtdx*(energy_f(i) - energy_f(i+1))

        ! Primitive update
        pressure(i) = (gamma - 1.0)*(energy(i) - 0.5*density(i)*velocity(i)*velocity(i))
        velocity(i) = momentum(i)/density(i)

        if (pressure(i) < 0.0) bad_cell = min(bad_cell, cell_offset + i)
    end do
    call co_min(bad_cell, result_image=1)
    if (image == 1) then
        if (bad_cell /= huge(bad_cell)) then
            write(error_unit,'("Negative pressure in cell ",i0)') bad_cell
            call abort("Negative pressure")
        end if
    end if

    if (t > t_end) exit
    t = t + dt

end do
sync all
if (image == 1) then
    call system_clock(time2)
    write(*,'("Completed ",i6, " steps in ",es13.6,"s")') &
        step, real(time2 - time1, real64) / real(clock_rate, real64)
    call do_text_output(dx, local_cells, density, pressure, velocity, energy)
end if
! Keep the coarrays available until image 1 finishes reading them.
sync all

end program cactuarF
