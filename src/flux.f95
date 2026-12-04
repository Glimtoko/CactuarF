module flux_functions
use iso_fortran_env, only: int32, real32
use riemann, only: solve, riemann_TRRS
use riemann_exact, only: fk
use riemann_sampler, only: sample
implicit none

contains

pure subroutine get_flux_from_sample( &
    uL, rhoL, PL, &
    uR, rhoR, PR, &
    gamma, &
    rho_f, mom_f, E_f, gamma_right, face_velocity &
)
! Returns fluxes calculated via sampling a Riemann solution (exact or
! approximate) at S = x/t = 0.0

! Inputs
real(kind=real32), intent(in) :: uL, rhoL, PL   ! Left-hand state
real(kind=real32), intent(in) :: uR, rhoR, PR   ! Right-hand state
real(kind=real32), intent(in) :: gamma   ! EoS parameter
real(kind=real32), intent(in), optional :: gamma_right

! Outputs
real(kind=real32), intent(out) :: rho_f, mom_f, E_f
real(kind=real32), intent(out), optional :: face_velocity


! Local data
real(kind=real32) :: rho, P, u, E, gammaR

gammaR = gamma
if (present(gamma_right)) gammaR = gamma_right

if (gamma == gammaR) then
! Use TRRS directly so LFortran does not have to capture a procedure
! pointer when lowering the OpenMP flux loop.
    call solve(uL, rhoL, PL, uR, rhoR, PR, gamma, riemann_TRRS, rho, P, u, E)
else
    call solve_two_gammas(uL, rhoL, PL, gamma, uR, rhoR, PR, gammaR, rho, P, u, E)
end if

! Convert Riemann solution in terms of primitive variables into conserved fluxes
rho_f = rho*u
mom_f = rho*u*u + P
E_f = u*(E + P)
if (present(face_velocity)) face_velocity = u

end subroutine

pure subroutine solve_two_gammas(uL, rhoL, PL, gammaL, uR, rhoR, PR, gammaR, rho, P, u, E)
real(real32), intent(in) :: uL, rhoL, PL, gammaL, uR, rhoR, PR, gammaR
real(real32), intent(out) :: rho, P, u, E
real(real32) :: low, high, pstar, ustar, fL, fR, gamma_sample, residual
integer :: iteration

! The sum of the two wave curves is monotone in positive pressure.
low = 0.0_real32
high = max(PL, PR)
do while (fk(high, PL, rhoL, gammaL) + fk(high, PR, rhoR, gammaR) < uL - uR)
    high = 2.0_real32 * high
end do
do iteration = 1, 64
    pstar = low + 0.5_real32 * (high - low)
    if (pstar == low .or. pstar == high) exit
    residual = fk(pstar, PL, rhoL, gammaL) + fk(pstar, PR, rhoR, gammaR) - (uL - uR)
    if (residual == 0.0_real32) exit
    if (residual > 0.0_real32) then
        high = pstar
    else
        low = pstar
    end if
end do
fL = fk(pstar, PL, rhoL, gammaL)
fR = fk(pstar, PR, rhoR, gammaR)
ustar = 0.5_real32 * (uL + uR + fR - fL)
call sample(pstar, ustar, 0.0_real32, 0.0_real32, uL, rhoL, PL, &
            uR, rhoR, PR, gammaL, .true., rho, P, u, gammaR)
gamma_sample = merge(gammaL, gammaR, ustar > 0.0_real32)
E = P / (gamma_sample - 1.0_real32) + 0.5_real32 * rho * u * u
end subroutine solve_two_gammas

end module flux_functions
