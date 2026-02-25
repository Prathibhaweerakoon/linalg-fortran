module linalg
    implicit none
contains

    ! Read matrix A and vector b from keyboard
    subroutine read_matrix(A, b, n)
        integer :: n, i, j
        real(8), allocatable :: A(:,:), b(:)

        print *, "Enter system size n:"
        read *, n

        allocate(A(n,n), b(n))

        print *, "Enter matrix A (row by row):"
        do i = 1, n
            read *, (A(i,j), j = 1, n)
        end do

        print *, "Enter right-hand side vector b:"
        read *, (b(i), i = 1, n)
    end subroutine read_matrix

    ! Print augmented matrix [A | b] (for debugging)
    subroutine printmtx(A, b, n)
        integer :: n, i, j
        real(8) :: A(n,n), b(n)

        print *
        print *, "Current augmented matrix:"

        do i = 1, n
            do j = 1, n
                write(*,'(F9.4)', advance="no") A(i,j)
            end do
            write(*,'(" | ", F9.4)') b(i)
        end do
    end subroutine printmtx

    ! Gaussian Elimination Method (GEM)
    subroutine gem(A, b, x, n)
        integer :: n, i, j, k
        real(8) :: A(n,n), b(n), x(n)
        real(8) :: m, sum

        print *, "Starting Gaussian elimination"
        call printmtx(A, b, n)

        ! Forward elimination
        do k = 1, n-1
            print *, "Elimination step ", k
            do i = k+1, n
                m = A(i,k)/A(k,k)
                print *, "Multiplier =", m
                do j = k, n
                    A(i,j) = A(i,j) - m*A(k,j)
                end do
                b(i) = b(i) - m*b(k)
                call printmtx(A, b, n)
            end do
        end do

        ! Back substitution
        print *, "Back substitution"
        do i = n, 1, -1
            sum = 0.0d0
            do j = i+1, n
                sum = sum + A(i,j)*x(j)
            end do
            x(i) = (b(i) - sum)/A(i,i)
            print *, "x(", i, ") =", x(i)
        end do
    end subroutine gem

end module linalg