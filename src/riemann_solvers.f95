module riemann_solvers
use iso_fortran_env, only: int32, real32
use riemann_api_mod
implicit none
! Since Fortran cannot elegantly return more than one value from a function, all
! of these routines will be subroutines, not functions

contains
pure subroutine riemann_PVRS1( &
    uL, rhoL, PL, uR, rhoR, PR, gamma, &
    Pstar, ustar, rhoLstar, rhoRstar, exact &
)

! Inputs
real(kind=real32), intent(in) :: uL, rhoL, PL   ! Left-hand state
real(kind=real32), intent(in) :: uR, rhoR, PR   ! Right-hand state
real(kind=real32), intent(in) :: gamma   ! EoS parameter

! Outputs
real(kind=real32), intent(out) :: Pstar, ustar, rhoLstar, rhoRstar
logical, intent(out) :: exact

! Local
real(kind=real32) :: aL, aR             ! Sound speeds
real(kind=real32) :: rho_bar, a_bar     ! Average density and sound speed

exact = .false.

aL = sqrt((gamma*PL)/rhoL)
aR = sqrt((gamma*PR)/rhoR)

rho_bar = 0.5*(rhoL + rhoR)
a_bar = 0.5*(aL + aR)

Pstar = 0.5*(PL + PR) + 0.5*(uL - uR)*(rho_bar*a_bar)
ustar = 0.5*(uL + uR) + 0.5*(PL - PR)/(rho_bar*a_bar)
rhoLstar = rhoL + (uL - ustar)*(rho_bar/a_bar)
rhoRstar = rhoR + (ustar - uR)*(rho_bar/a_bar)


end subroutine riemann_PVRS1


pure subroutine riemann_PVRS2( &
    uL, rhoL, PL, uR, rhoR, PR, gamma, &
    Pstar, ustar, rhoLstar, rhoRstar, exact &
)

! Inputs
real(kind=real32), intent(in) :: uL, rhoL, PL   ! Left-hand state
real(kind=real32), intent(in) :: uR, rhoR, PR   ! Right-hand state
real(kind=real32), intent(in) :: gamma   ! EoS parameter

! Outputs
real(kind=real32), intent(out) :: Pstar, ustar, rhoLstar, rhoRstar
logical, intent(out) :: exact

! Local
real(kind=real32) :: aL, aR             ! Sound speeds
real(kind=real32) :: CL, CR             ! Sound speed * density
real(kind=real32) :: rho_bar, a_bar     ! Average density and sound speed
real(kind=real32) :: f                  ! Common factor in equations

exact = .false.

aL = sqrt((gamma*PL)/rhoL)
aR = sqrt((gamma*PR)/rhoR)

CL = rhoL * aL
CR = rhoR * aR

f = 1.0/(CL + CR)

Pstar = f*(CR*PL + CL*PR + CL*CR*(uL - uR))
ustar = f*(CL*uL + CR*uR + (PL - PR))
rhoLstar = rhoL + (Pstar - PL)/(aL**2)
rhoRstar = rhoR + (Pstar - PR)/(aR**2)

end subroutine riemann_PVRS2


pure subroutine riemann_TRRS( &
    uL, rhoL, PL, uR, rhoR, PR, gamma, &
    Pstar, ustar, rhoLstar, rhoRstar, exact &
)

! Inputs
real(kind=real32), intent(in) :: uL, rhoL, PL   ! Left-hand state
real(kind=real32), intent(in) :: uR, rhoR, PR   ! Right-hand state
real(kind=real32), intent(in) :: gamma   ! EoS parameter

! Outputs
real(kind=real32), intent(out) :: Pstar, ustar, rhoLstar, rhoRstar
logical, intent(out) :: exact

! Local
real(kind=real32) :: aL, aR             ! Sound speeds
real(kind=real32) :: rho_bar, a_bar     ! Average density and sound speed
real(kind=real32) :: PLR                ! Pressure ratio in cell
real(kind=real32) :: z                  ! Common power in equations

exact = .false.

aL = sqrt((gamma*PL)/rhoL)
aR = sqrt((gamma*PR)/rhoR)

z = (gamma - 1.0)/(2.0*gamma)
PLR = (PL/PR)**z

ustar = PLR*uL/aL + uR/aR + 2.0*(PLR - 1.0)/(gamma - 1.0)
ustar = ustar / (PLR/aL + 1.0/aR)

Pstar = 0.5*( &
    PL*(1 + (gamma - 1.0)/(2*aL)*(uL - ustar))**(1.0/z) + &
    PR*(1 + (gamma - 1.0)/(2*aR)*(ustar - uR))**(1.0/z) &
)

rhoLstar = rhoL*(Pstar/PL)**(1/gamma)
rhoRstar = rhoR*(Pstar/PR)**(1/gamma)

end subroutine riemann_TRRS


pure subroutine riemann_TSRS( &
    uL, rhoL, PL, uR, rhoR, PR, gamma, &
    Pstar, ustar, rhoLstar, rhoRstar, exact &
)

! Inputs
real(kind=real32), intent(in) :: uL, rhoL, PL   ! Left-hand state
real(kind=real32), intent(in) :: uR, rhoR, PR   ! Right-hand state
real(kind=real32), intent(in) :: gamma   ! EoS parameter

! Outputs
real(kind=real32), intent(out) :: Pstar, ustar, rhoLstar, rhoRstar
logical, intent(out) :: exact

! Local
real(kind=real32) :: aaL, aaR               ! Sound speeds
real(kind=real32) :: f                      ! Common factor in equations
real(kind=real32) :: AL, AR, BL, BR, gL, gR ! Terms in equation
real(kind=real32) :: rho_bar, a_bar         ! Average density and sound speed
real(kind=real32) :: Pguess                 ! Initial pressure guess from PVRS

exact = .false.

f = (gamma - 1.0)/(gamma + 1.0)

AL = 2.0/((gamma + 1.0)*rhoL)
AR = 2.0/((gamma + 1.0)*rhoR)
BL = f*PL
BR = f*PR

! Initial guess at pressure from PVRS model
aaL = sqrt((gamma*PL)/rhoL)
aaR = sqrt((gamma*PR)/rhoR)
rho_bar = 0.5*(rhoL + rhoR)
a_bar = 0.5*(aaL + aaR)

Pguess = 0.5*(PL + PR) + 0.5*(uL - uR)*(rho_bar*a_bar)
Pguess = max(Pguess, 0.0_real32)

gL = sqrt(AL/(Pguess + BL))
gR = sqrt(AR/(Pguess + BR))

Pstar = gL*PL + gR*PR - (uR - uL)
Pstar = Pstar / (gL + gR)

ustar = 0.5*(uL + uR) + 0.5*((Pstar - PR)*gR - (Pstar - PL)*gL)

rhoLstar = rhoL * ((Pstar/PL + f)/(f*Pstar/PL + 1))
rhoRstar = rhoR * ((Pstar/PR + f)/(f*Pstar/PR + 1))

end subroutine riemann_TSRS


end module riemann_solvers
