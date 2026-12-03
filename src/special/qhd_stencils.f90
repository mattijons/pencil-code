! $Id$

!  Stencil routines shared by qhd_bohm and qhd_xc. It is not a module of its own.
!  The host module declares lactive, stencil_reach, d1_weight and d2_weight.
!***********************************************************************
    function glnrho_dot_hessian(p,i) result(g)

! sum_j (d_j ln(n)) (d_i d_j ln(n))

      type (pencil_case), intent(in) :: p
      integer, intent(in) :: i
      real, dimension(nx) :: g

      integer :: j

      g = 0.0
      do j = 1, 3
        g = g + p%glnrho(:,j)*p%hlnrho(:,i,j)
      enddo

    endfunction glnrho_dot_hessian
!***********************************************************************
    function grad_laplacian_lnrho(f,i) result(g)

! d_i lap(ln(n)) = sum_j d_i d_j d_j ln(n)

      use Deriv, only: der3

      real, dimension(mx,my,mz,mfarray), intent(in) :: f
      integer, intent(in) :: i
      real, dimension(nx) :: g

      real, dimension(nx) :: d3lnrho
      integer :: j

      g = 0.0
      do j = 1, 3
        if (.not.lactive(j)) cycle
        if (j==i) then
          call der3(f,ilnrho,d3lnrho,i)
          g = g + d3lnrho
        else
          g = g + mixed_third_derivative_lnrho(f,i,j)
        endif
      enddo

    endfunction grad_laplacian_lnrho
!***********************************************************************
    function mixed_third_derivative_lnrho(f,i,j) result(d3)

! d_i d_j d_j ln(n) at the current pencil (m,n), for i /= j.

      real, dimension(mx,my,mz,mfarray), intent(in) :: f
      integer, intent(in) :: i, j
      real, dimension(nx) :: d3

      real, dimension(3) :: inv_dx
      integer, dimension(3) :: offset
      real :: w1
      integer :: a, b

      inv_dx = (/ dx_1(l1), dy_1(m), dz_1(n) /)

      d3 = 0.0
      do a = -stencil_reach, stencil_reach
        if (a==0) cycle
        w1 = sign(1,a)*d1_weight(abs(a))
        do b = -stencil_reach, stencil_reach
          offset = 0
          offset(i) = a
          offset(j) = b
          d3 = d3 + w1*d2_weight(abs(b))*f(l1+offset(1):l2+offset(1), &
                                          m+offset(2),n+offset(3),ilnrho)
        enddo
      enddo
      d3 = d3*inv_dx(i)*inv_dx(j)**2

    endfunction mixed_third_derivative_lnrho
!***********************************************************************
    function first_derivative_weights(p) result(w)

! Weights of the central first derivative of order 2p, in units of 1/h:
!   f'(0) = sum_{k=1}^p w(k) (f(+k) - f(-k)).
! Closed-form solution of the Taylor moment conditions.

      integer, intent(in) :: p
      real, dimension(p) :: w

      integer :: k

      do k = 1, p
        w(k) = (-1.0)**(k+1)*factorial(p)**2/(k*factorial(p-k)*factorial(p+k))
      enddo

    endfunction first_derivative_weights
!***********************************************************************
    function second_derivative_weights(p) result(w)

! Weights of the central second derivative of order 2p, in units of 1/h^2:
!   f''(0) = w(0) f(0) + sum_{k=1}^p w(k) (f(+k) + f(-k)).

      integer, intent(in) :: p
      real, dimension(0:p) :: w

      integer :: k

      do k = 1, p
        w(k) = 2.0*(-1.0)**(k+1)*factorial(p)**2/(k**2*factorial(p-k)*factorial(p+k))
      enddo
      w(0) = -2.0*sum(w(1:p))

    endfunction second_derivative_weights
!***********************************************************************
    function factorial(n) result(fact)

      integer, intent(in) :: n
      real :: fact

      integer :: i

      fact = 1.0
      do i = 2, n
        fact = fact*i
      enddo

    endfunction factorial
!***********************************************************************
    function nyquist_k2(dx_1_x,dy_1_m,dz_1_n) result(k2)

! (largest wavevector)^2 on the grid, over the active directions.

      real, dimension(nx), intent(in) :: dx_1_x
      real, intent(in) :: dy_1_m, dz_1_n
      real, dimension(nx) :: k2

      k2 = 0.0
      if (lactive(1)) k2 = k2 + dx_1_x**2
      if (lactive(2)) k2 = k2 + dy_1_m**2
      if (lactive(3)) k2 = k2 + dz_1_n**2
      k2 = pi**2*k2

    endfunction nyquist_k2
