module abort_mod
use iso_fortran_env, only: error_unit
implicit none (type, external)

private
public :: abort

contains

subroutine abort(reason)
character(len=*), intent(in) :: reason

write(error_unit,'("CactuarF has encountered an abort condition:")')
write(error_unit,'(a)') reason

flush(error_unit)
error stop 1, quiet=.true.

end subroutine abort

end module abort_mod
