! Reproduce with: lfortran --openmp --show-llvm openmp_concurrent_repro.f90
! A successful build and run should print 72.
! LFortran 0.69.0-863-g926b69b5c1 (macOS ARM64) reports:
! AssertFailed: !ASR::is_a<ASR::Pointer_t>(*e->m_type)
! Reading the shared scalar dx inside DO CONCURRENT triggers the assertion.
! Assigning x(i) = dx also reproduces it. Using the literal 2.0 in place of
! dx, or replacing DO CONCURRENT with an ordinary DO, avoids the assertion.
! Adding firstprivate(dx) to !$omp parallel also compiles, but the executable
! then attempts to access x(9) with four threads.
program openmp_concurrent_repro
    implicit none
    integer :: first, last, i
    real :: dx, x(8)

    dx = 2.0
    !$omp parallel firstprivate(dx)
    !$omp do private(last)
    do first = 1, 7, 2
        last = first + 1
        do concurrent (i = first:last)
            ! The shared read of dx triggers the assertion during lowering.
            x(i) = real(i) * dx
        end do
    end do
    !$omp end do
    !$omp end parallel

    print *, sum(x)
end program openmp_concurrent_repro
