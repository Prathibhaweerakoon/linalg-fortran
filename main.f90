program main
    use linalg
    implicit none

    integer :: n
    real(8), allocatable :: A(:,:), b(:), x(:)

    ! Read system from user
    call read_matrix(A, b, n)

    ! Allocate solution vector
    allocate(x(n))

    ! Solve Ax = b using Gaussian elimination
    call gem(A, b, x, n)

    ! Print final solution
    print *, "Computed solution vector:"
    print *, x

end program main