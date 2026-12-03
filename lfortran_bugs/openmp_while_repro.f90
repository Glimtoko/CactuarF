! Build with: lfortran --openmp --openmp-lib-dir=/path/to/lib openmp_while_repro.f90 -o repro
! Run with: OMP_NUM_THREADS=4 ./repro
! Expected: 2 16. LFortran 0.69.0-863-g926b69b5c1 on macOS ARM64 prints 0 0.
program openmp_while_repro
    implicit none
    integer :: step, first, i
    integer :: a(8)

    a = 0
    step = 0
    do while (.true.)
        step = step + 1
        do first = 1, 7, 2
            do concurrent (i = first:first+1)
                a(i) = step
            end do
        end do
        if (step == 2) exit
    end do

    print *, step, sum(a)
end program openmp_while_repro
