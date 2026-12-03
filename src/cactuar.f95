program cactuarF
!$ use omp_lib, only: omp_get_num_threads
use iso_fortran_env, only: int32, int64, real64
use riemann, only: & 
    solve, riemann_iterative, riemann_PVRS1, &
    riemann_PVRS2, riemann_TRRS, riemann_TSRS, &
    riemann_API

use flux_functions, only: get_flux_from_sample
use text_output, only: do_text_output
use abort_mod, only: abort

implicit none (type, external)

integer(kind=int32) :: ncells = 30000 ! Number of cells in problem
real(kind=real64) :: L = 1.0_real64   ! Length of domain
real(kind=real64) :: x0 = 0.5_real64  ! Position of interface/membrane
real(kind=real64) :: gamma = 1.4_real64 ! EoS parameter, ratio of specific heats
real(kind=real64) :: dtmax = 0.1_real64
integer(kind=int32) :: solver = 5
real(kind=real64) :: CFL = 0.6_real64 ! CFL parameter (0 < CFL <= 1.0)
character(len=40) :: input_file

integer(kind=int32) :: control
integer :: thread_count

! Mesh data
real(kind=real64), dimension(:), allocatable :: x   ! Mesh coordinates

! Conserved quantities
real(kind=real64), dimension(:), allocatable :: density
real(kind=real64), dimension(:), allocatable :: momentum
real(kind=real64), dimension(:), allocatable :: energy

! Primitive quantities
real(kind=real64), dimension(:), allocatable :: pressure
real(kind=real64), dimension(:), allocatable :: velocity

! Fluxes
real(kind=real64), dimension(:), allocatable :: density_f
real(kind=real64), dimension(:), allocatable :: momentum_f
real(kind=real64), dimension(:), allocatable :: energy_f

! Other lengths etc.
real(kind=real64) :: dx     ! Cell size
integer(kind=int32), parameter :: block_size = 256
integer(kind=int32) :: i, first, last, bad_cell

! Used in main loop
real(kind=real64) :: t      ! Current time
real(kind=real64) :: wave_speed(block_size)
real(kind=real64) :: S      ! Characteristic wave speed
real(kind=real64) :: dt     ! Timestep from CFL condition
real(kind=real64) :: dtdx   ! dt/dx, used in Godunov update
integer(kind=int32) :: step ! Current step

integer(kind=int32) :: status   ! Command argument status

! Runtime
integer(kind=int64) :: time1, time2, clock_rate

! Output
integer(kind=int32) :: fnum     ! File number

! Problem setup
real(kind=real64) :: rhoL, uL, PL       ! Left hand state
real(kind=real64) :: rhoR, uR, PR       ! Right hand state
real(kind=real64) :: t_end              ! End time

procedure(riemann_API), pointer :: model

namelist /input/ncells, L, x0, gamma, dtmax, solver, CFL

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

thread_count = 1
!$omp parallel
!$omp single
!$ thread_count = omp_get_num_threads()
!$omp end single
!$omp end parallel
write(*,'("Threads: ",i0)') thread_count

! Read input file
call get_command_argument(number=1, value=input_file, status=status)

if (status == 0) then
    ! Valid input file, so read it
    open(newunit=control, file=input_file)
    read(control, nml=input)
elseif (status < 0) then
    ! Invalid filename
    call abort("Invalid input file name (probably > 40 characters)")
else
    ! No input file
    write(*,'("Using defualt setup")')
end if

write(*, nml=input)

! Check input sanity
if (CFL <= 0.0 .or. CFL > 1.0) then
    call abort("CFL must be in the range 0 < CFL <= 1")
else if (CFL > 0.7) then
    write(*,'("Warning, CFL greater than 0.7 is likely to lead to an")')
    write(*,'("unstable solution.")')
end if

! Set Riemann solver
select case(solver)
    case(1)
        write(*,'("Using iterative Riemann solver")')
        model => riemann_iterative
    case(2)
        write(*,'("Using PVRS solver (first form)")')
        model => riemann_PVRS1
    case(3)
        write(*,'("Using PVRS solver (second form)")')
        model => riemann_PVRS2
    case(4)
        write(*,'("Using TSRS solver")')
        model => riemann_TSRS
    case(5)
        write(*,'("Using TRRS solver")')
        model => riemann_TRRS
    case default
        call abort("Invalid value for SOLVER")
end select

! Allocate arrays from 0 to ncells+1 to allow for ghosts/boundaries
allocate(x(0:ncells+1)); x = 0.0

allocate(density(0:ncells+1)); density = 0.0
allocate(momentum(0:ncells+1)); momentum = 0.0
allocate(energy(0:ncells+1)); energy = 0.0

allocate(density_f(1:ncells+1)); density_f = 0.0
allocate(momentum_f(1:ncells+1)); momentum_f = 0.0
allocate(energy_f(1:ncells+1)); energy_f = 0.0

allocate(pressure(0:ncells+1)); pressure = 0.0
allocate(velocity(0:ncells+1)); velocity = 0.0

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
write(*,'(/"Total number of cells = ",i6," => cell size = ",f13.9,"cm")') ncells, dx

! OpenMP distributes mesh blocks; DO CONCURRENT describes the independent
! cell iterations within each block.
!$omp parallel do schedule(static) private(last)
do first = 1, ncells+1, block_size
    last = min(first + block_size - 1, ncells+1)
    do concurrent (i = first:last)
        x(i) = (i-0.5) * dx
    end do
end do

! Set initial density and pressure fields
!$omp parallel do schedule(static) private(last)
do first = 1, ncells, block_size
    last = min(first + block_size - 1, ncells)
    do concurrent (i = first:last)
        block
            real(kind=real64) :: xupper, ein

            xupper = x(i) + dx/2.0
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
        end block
    end do
end do

! Set boundary cells - transmissive
print *, "LEFT BOUNDARY"
density(0) = density(1)
momentum(0) = momentum(1)
pressure(0) = pressure(1)
velocity(0) = velocity(1)
energy(0) = energy(1)

print *, "RIGHT BOUNDARY"
density(ncells+1) = density(ncells)
momentum(ncells+1) = momentum(ncells)
pressure(ncells+1) = pressure(ncells)
velocity(ncells+1) = velocity(ncells)
energy(ncells+1) = energy(ncells)

t = 0.0
step = 0
call system_clock(time1, clock_rate)
do while (.true.)
    step = step + 1
    S = 0.0
    !$omp parallel do schedule(static) private(last, wave_speed) reduction(max:S)
    do first = 1, ncells+1, block_size
        last = min(first + block_size - 1, ncells+1)
        do concurrent (i = first:last)
            wave_speed(i-first+1) = sqrt((gamma*pressure(i))/density(i)) + velocity(i)
        end do
        S = max(S, maxval(wave_speed(1:last-first+1)))
    end do

    dt = min(dtmax, cfl*dx/S)

    if (dt <= 0.0) then
        write(*,'("ERROR: dt = ",es9.3)') dt
        stop
    end if
    write(*,'("Step: ",i6,", t:",es13.6,", dt:",es13.6)') step, t, dt

    ! Get fluxes - need to include right-hand boundary cell
    !$omp parallel do schedule(static) private(last)
    do first = 1, ncells+1, block_size
        last = min(first + block_size - 1, ncells+1)
        do concurrent (i = first:last)
            call get_flux_from_sample( &
                velocity(i-1), density(i-1), pressure(i-1), &
                velocity(i), density(i), pressure(i), gamma, model, &
                density_f(i), momentum_f(i), energy_f(i) &
            )
        end do
    end do

    dtdx = dt/dx

    ! Perform Godunov update
    !$omp parallel do schedule(static) private(last)
    do first = 1, ncells, block_size
        last = min(first + block_size - 1, ncells)
        do concurrent (i = first:last)
            ! Conservative update
            density(i) = density(i) + dtdx*(density_f(i) - density_f(i+1))
            momentum(i) = momentum(i) + dtdx*(momentum_f(i) - momentum_f(i+1))
            energy(i) = energy(i) + dtdx*(energy_f(i) - energy_f(i+1))

            ! Primitive update
            pressure(i) = (gamma - 1.0)*(energy(i) - 0.5*density(i)*velocity(i)*velocity(i))
            velocity(i) = momentum(i)/density(i)
        end do
    end do

    bad_cell = findloc(pressure(1:ncells) < 0.0, .true., dim=1)
    if (bad_cell /= 0) then
        write(*,'("Negative pressure in cell ",i5)') bad_cell
        write(*,'("Pressure = ",f7.3)') pressure(bad_cell)
        write(*,'("Energy = ",f7.3)') energy(bad_cell)
        write(*,'("Density = ",f7.3)') density(bad_cell)
        write(*,'("Velocity = ",f7.3)') velocity(bad_cell)
        stop
    end if

    if (t > t_end) exit
    t = t + dt

!     if (step > 2) exit
end do
call system_clock(time2)

write(*,'("Completed ",i6, " steps in ",es13.6,"s")') step, real(time2 - time1, real64) / real(clock_rate, real64)

! Final output
call do_text_output(x, density, pressure, velocity, energy)

end program cactuarF
