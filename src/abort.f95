module abort_mod
implicit none (type, external)

private
public :: abort

contains

subroutine abort(reason)
character(len=*), intent(in) :: reason

write(*,'("CactuarF has encountered an abort condition:")')
write(*,'(a)') reason

error stop 1

end subroutine abort

end module abort_mod
