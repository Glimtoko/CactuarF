module text_output
use iso_fortran_env, only: real64
use abort_mod, only: abort
implicit none (type, external)
private
public :: do_text_output

contains

! Called by image 1 while the other images keep their mesh data available.
subroutine do_text_output(dx, local_cells, density, pressure, velocity, energy)
real(kind=real64), intent(in) :: dx
integer, intent(in) :: local_cells[*]
real(kind=real64), allocatable, intent(in) :: density(:)[:], pressure(:)[:], velocity(:)[:], energy(:)[:]

integer :: image, cells, offset, i, global_cell
integer :: unitnum=70, status
character(len=256) :: io_message
real(kind=real64) :: x, ein
real(kind=real64) :: rho(size(density)), p(size(pressure)), u(size(velocity)), total_energy(size(energy))

open(unit=unitnum, file='output.f001.csv', status='replace', action='write', iostat=status, iomsg=io_message)
if (status /= 0) call abort(trim(io_message))
write(unitnum, '(a)', iostat=status, iomsg=io_message) 'cell,x,density,pressure,velocity,internal_energy'
if (status /= 0) call abort(trim(io_message))

offset = 0
do image = 1, num_images()
    cells = local_cells[image]
    rho(1:cells) = density(1:cells)[image]
    p(1:cells) = pressure(1:cells)[image]
    u(1:cells) = velocity(1:cells)[image]
    total_energy(1:cells) = energy(1:cells)[image]
    do i = 1, cells
        global_cell = offset + i
        x = (global_cell - 0.5) * dx
        ein = total_energy(i)/rho(i) - 0.5*u(i)*u(i)
        write(unitnum, '(i0,5(",",es24.16e3))', iostat=status, iomsg=io_message) &
            global_cell, x, rho(i), p(i), u(i), ein
        if (status /= 0) call abort(trim(io_message))
    end do
    offset = offset + cells
end do
close(unitnum, iostat=status, iomsg=io_message)
if (status /= 0) call abort(trim(io_message))
end subroutine do_text_output

end module text_output
