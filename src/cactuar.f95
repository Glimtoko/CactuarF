program cactuarF
use iso_fortran_env, only: int32, int64, real32

use flux_functions, only: get_flux_from_sample
use text_output, only: do_text_output
use abort_mod, only: abort

implicit none (type, external)

integer(kind=int32) :: ncells = 30000 ! Number of cells in problem
real(kind=real32) :: L = 1.0_real32   ! Length of domain
real(kind=real32) :: x0 = 0.5_real32  ! Position of interface/membrane
real(kind=real32) :: gamma = 1.4_real32 ! EoS parameter, ratio of specific heats
real(kind=real32) :: dtmax = 0.1_real32
integer(kind=int32) :: solver = 5   ! Retained for compatibility with old input decks
real(kind=real32) :: CFL = 0.6_real32 ! CFL parameter (0 < CFL <= 1.0)
character(len=40) :: input_file

integer(kind=int32) :: control

! Mesh data
real(kind=real32), dimension(:), allocatable :: x   ! Mesh coordinates

! Conserved quantities
real(kind=real32), dimension(:), allocatable :: density
real(kind=real32), dimension(:), allocatable :: momentum
real(kind=real32), dimension(:), allocatable :: energy

! Primitive quantities
real(kind=real32), dimension(:), allocatable :: pressure
real(kind=real32), dimension(:), allocatable :: velocity

! Fluxes
real(kind=real32), dimension(:), allocatable :: density_f
real(kind=real32), dimension(:), allocatable :: momentum_f
real(kind=real32), dimension(:), allocatable :: energy_f

! Other lengths etc.
real(kind=real32) :: dx     ! Cell size
real(kind=real32) :: xupper, ein
integer(kind=int32) :: i, bad_cell, j

! Used in main loop
real(kind=real32) :: t      ! Current time
real(kind=real32) :: S      ! Characteristic wave speed
real(kind=real32) :: dt     ! Timestep from CFL condition
real(kind=real32) :: dtdx   ! dt/dx, used in Godunov update
integer(kind=int32) :: step ! Current step

integer(kind=int32) :: status   ! Command argument status

! Runtime
integer(kind=int64) :: time1, time2, clock_rate

! Output
integer(kind=int32) :: fnum     ! File number

! Problem setup
real(kind=real32) :: rhoL, uL, PL       ! Left hand state
real(kind=real32) :: rhoR, uR, PR       ! Right hand state
real(kind=real32) :: t_end              ! End time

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

if (solver /= 5) write(*,'("Ignoring legacy solver setting ",i0,". Fluxes use TRRS.")') solver
write(*,'("Using TRRS solver")')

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

! Each iteration writes a different cell of the shared mesh arrays.
do concurrent (i = 1:ncells+1) default(none) shared(x, dx)
    x(i) = (i-0.5) * dx
end do

! Set initial density and pressure fields
do concurrent (i = 1:ncells) default(none) &
    shared(x, dx, x0, rhoL, uL, PL, rhoR, uR, PR, gamma) &
    shared(density, momentum, pressure, velocity, energy) local(xupper, ein)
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
do j = 1, 1000000
    step = step + 1
    S = 0.0
    do concurrent (i = 1:ncells+1) default(none) shared(gamma, pressure, density, velocity) reduce(max:S)
        S = max(S, sqrt((gamma*pressure(i))/density(i)) + velocity(i))
    end do

    dt = min(dtmax, cfl*dx/S)

    if (dt <= 0.0) then
        write(*,'("ERROR: dt = ",es9.3)') dt
        stop
    end if
    write(*,'("Step: ",i6,", t:",es13.6,", dt:",es13.6)') step, t, dt

    ! Get fluxes - need to include right-hand boundary cell
    do concurrent (i = 1:ncells+1) default(none) &
        shared(velocity, density, pressure, gamma, density_f, momentum_f, energy_f)
        call get_flux_from_sample( &
            velocity(i-1), density(i-1), pressure(i-1), &
            velocity(i), density(i), pressure(i), gamma, &
            density_f(i), momentum_f(i), energy_f(i) &
        )
    end do

    dtdx = dt/dx

    ! Perform Godunov update
    do concurrent (i = 1:ncells) default(none) shared(dtdx, gamma) &
        shared(density, momentum, energy, pressure, velocity, density_f, momentum_f, energy_f)
        ! Conservative update
        density(i) = density(i) + dtdx*(density_f(i) - density_f(i+1))
        momentum(i) = momentum(i) + dtdx*(momentum_f(i) - momentum_f(i+1))
        energy(i) = energy(i) + dtdx*(energy_f(i) - energy_f(i+1))

        ! Primitive update
        pressure(i) = (gamma - 1.0)*(energy(i) - 0.5*density(i)*velocity(i)*velocity(i))
        velocity(i) = momentum(i)/density(i)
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

write(*,'("Completed ",i6, " steps in ",es13.6,"s")') step, real(time2 - time1, real32) / real(clock_rate, real32)

! Final output
call do_text_output(x, density, pressure, velocity, energy)

end program cactuarF
