! Build with: lfortran --openmp --openmp-lib-dir=/path/to/lib openmp_while_repro.f90 -o repro
! Run with: OMP_NUM_THREADS=4 ./repro
! Expected: 2 16. LFortran 0.69.0-863-g926b69b5c1 on macOS ARM64 prints 0 0.
! The --openmp compiler flag triggers the issue with standard DO CONCURRENT.
program openmp_while_repro
    implicit none
    integer :: step, i
    integer :: a(8)

    a = 0
    step = 0
    do while (.true.)
        step = step + 1
        do concurrent (i = 1:8) default(none) shared(a, step)
            a(i) = step
        end do
        if (step == 2) exit
    end do

    print *, step, sum(a)
end program openmp_while_repro
