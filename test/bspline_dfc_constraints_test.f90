!*****************************************************************************************
!>
!  Tests for [[dfc]] with constraints. For the inequality constraints, the data
!  doesn't determine all of the coefficients (there is no data in some of the
!  intervals).
!
!  * [[drotmg]] with very large and small weights.
!  * Constraints that are satisfied by the polynomial the data is from: there is
!    a solution that fits the data and satisfies the constraints.
!  * Constraints that contradict each other: there is no solution (`mode=2`).
!  * Equality constraints, where one of them is redundant (always true, or
!    specified twice): the others must still be satisfied.
!  * A very loose bound (i.e., a large number used to mean "no limit") doesn't
!    affect the accuracy of the other constraints.

    program bspline_dfc_constraints_test

    use bspline_module
    use bspline_blas_module, only: drotmg
    use bspline_kinds_module, only: wp, ip
    use, intrinsic :: iso_fortran_env, only: real64

    implicit none

    integer :: nfail   !! number of failed checks
    integer :: ncheck  !! number of checks

    nfail = 0
    ncheck = 0

    call test_drotmg()
    call test_consistent()
    call test_contradictory()
    call test_redundant()
    call test_loose_bound()

    write(*,*) ''
    write(*,*) ncheck, ' checks'
    if (nfail > 0) then
        write(*,*) nfail, ' checks FAILED'
        error stop 'dfc constraints test failed'
    else
        write(*,*) 'all dfc constraints tests PASSED'
    end if

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Record a pass/fail result.

    subroutine check(name, ok)

    character(len=*),intent(in) :: name  !! name of the check
    logical,intent(in)          :: ok    !! true if the check passed

    ncheck = ncheck + 1
    if (.not. ok) then
        write(*,'(A)') 'FAIL: '//name
        nfail = nfail + 1
    end if

    end subroutine check
!*****************************************************************************************

!*****************************************************************************************
!>
!  A tolerance that is suitable for double precision, increased if the real kind
!  is less precise (`REAL32`).

    pure function kind_tol(t) result(tol)

    real(wp),intent(in) :: t  !! tolerance for double precision
    real(wp) :: tol           !! tolerance for the real kind `wp`

    tol = t * max(1.0_wp, real(epsilon(1.0_wp)/epsilon(1.0_real64),wp))

    end function kind_tol
!*****************************************************************************************

!*****************************************************************************************
!>
!  The `ider` derivative of a polynomial of degree `nord-1`.

    pure function poly(x, nord, ider) result(f)

    real(wp),intent(in)    :: x     !! abscissa
    integer(ip),intent(in) :: nord  !! spline order
    integer(ip),intent(in) :: ider  !! derivative
    real(wp) :: f

    integer(ip) :: i, j  !! counters
    real(wp) :: c        !! coefficient

    f = 0.0_wp
    do j = nord-1, ider, -1
        c = (-1.0_wp)**j
        do i = 0, ider-1
            c = c*real(j-i,wp)
        end do
        f = c + f*(x-0.3_wp)
    end do

    end function poly
!*****************************************************************************************

!*****************************************************************************************
!>
!  Knots for `nint` equal intervals on `[0,1]`, with `nord` knots at each end.

    pure function knots(nord, nint) result(bkpt)

    integer(ip),intent(in) :: nord  !! spline order
    integer(ip),intent(in) :: nint  !! number of intervals
    real(wp),dimension(2*nord+nint-1) :: bkpt

    integer(ip) :: i  !! counter

    bkpt(1:nord) = 0.0_wp
    do i = 1, nint-1
        bkpt(nord+i) = real(i,wp)/real(nint,wp)
    end do
    bkpt(nord+nint:) = 1.0_wp

    end function knots
!*****************************************************************************************

!*****************************************************************************************
!>
!  Call [[dfc]] with inequality constraints.

    subroutine fit(nord, bkpt, x, y, xconst, yconst, nderiv, coeff, mode)

    integer(ip),intent(in) :: nord            !! spline order
    real(wp),dimension(:),intent(in) :: bkpt  !! knots
    real(wp),dimension(:),intent(in) :: x, y  !! data
    real(wp),dimension(:),intent(in) :: xconst, yconst  !! constraints
    integer(ip),dimension(:),intent(in) :: nderiv       !! type of the constraints
    real(wp),dimension(:),allocatable,intent(out) :: coeff  !! coefficients
    integer(ip),intent(out) :: mode           !! status from [[dfc]]

    integer(ip) :: nbkpt, nd, nc, l, lw, iw1
    real(wp),dimension(:),allocatable :: w, sd
    integer(ip),dimension(:),allocatable :: iw

    nbkpt = size(bkpt,kind=ip)
    nd = size(x,kind=ip)
    nc = size(xconst,kind=ip)
    allocate(coeff(nbkpt-nord), sd(nd))
    sd = 0.0_wp
    coeff = 0.0_wp
    l = nbkpt-nord+1
    iw1 = nc + 2*l
    lw = (nbkpt-nord+3)*(nord+1) + 2*max(nd,nbkpt) + nbkpt + nord**2 + &
         (l+nc)*l + 2*l + (nc+l) + (nc+2)*(l+6)
    allocate(w(lw), iw(iw1))
    w = 0.0_wp
    iw = 0
    iw(1) = lw
    iw(2) = iw1
    mode = 1
    call dfc(nd,x,y,sd,nord,nbkpt,bkpt,nc,xconst,yconst,nderiv,mode,coeff,w,iw)

    end subroutine fit
!*****************************************************************************************

!*****************************************************************************************
!>
!  Evaluate a derivative of the spline.

    function val(x, ider, nord, bkpt, coeff) result(f)

    real(wp),intent(in) :: x                  !! abscissa
    integer(ip),intent(in) :: ider            !! derivative
    integer(ip),intent(in) :: nord            !! spline order
    real(wp),dimension(:),intent(in) :: bkpt  !! knots
    real(wp),dimension(:),intent(in) :: coeff !! coefficients
    real(wp) :: f

    integer(ip) :: iflag, inbvx
    real(wp),dimension(3*nord) :: w0

    inbvx = 1
    call db1val(x,ider,bkpt,size(coeff,kind=ip),nord,coeff,f,iflag,inbvx,w0)
    if (iflag /= 0) error stop 'db1val failed'

    end function val
!*****************************************************************************************

!*****************************************************************************************
!>
!  The transformation from [[drotmg]] must make the second component zero, and
!  not change the weighted length of any vector.

    subroutine test_drotmg()

    integer(ip) :: i, j, k
    real(wp) :: d1, d2, x1, y1, d1n, d2n, x1n, a, b, s, sn, tol
    real(wp),dimension(5) :: p
    real(wp),dimension(2,2) :: h
    real(wp),dimension(3),parameter :: ys = [0.01_wp, 0.7_wp, 30.0_wp]
    real(wp),parameter :: u = 0.6_wp, v = -1.7_wp  !! another vector
    logical :: ok

    tol = 100.0_wp*epsilon(1.0_wp)
    ok = .true.
    do i = -30, 30, 5
        do j = -30, 30, 5
            do k = 1, size(ys)
                d1 = 2.0_wp*10.0_wp**i
                d2 = 3.0_wp*10.0_wp**j
                x1 = 1.3_wp
                y1 = ys(k)
                d1n = d1
                d2n = d2
                x1n = x1
                p = 0.0_wp
                call drotmg(d1n,d2n,x1n,y1,p)
                select case (nint(p(1)))
                case (-1); h = reshape(p(2:5), [2,2])
                case (0);  h = reshape([1.0_wp,p(3),p(4),1.0_wp], [2,2])
                case (1);  h = reshape([p(2),-1.0_wp,1.0_wp,p(5)], [2,2])
                case default; h = reshape([1.0_wp,0.0_wp,0.0_wp,1.0_wp], [2,2])
                end select
                ! the first vector: (x1,y1) -> (x1n,0)
                a = h(1,1)*x1 + h(1,2)*y1
                b = h(2,1)*x1 + h(2,2)*y1
                if (abs(a-x1n) > tol*abs(x1n)) ok = .false.
                if (abs(b) > tol*(abs(h(2,1)*x1)+abs(h(2,2)*y1))) ok = .false.
                ! the weighted length of the other vector
                a = h(1,1)*u + h(1,2)*v
                b = h(2,1)*u + h(2,2)*v
                s = d1*u**2 + d2*v**2
                sn = d1n*a**2 + d2n*b**2
                if (abs(sn-s) > tol*s) ok = .false.
            end do
        end do
    end do
    call check('drotmg: large and small weights', ok)

    end subroutine test_drotmg
!*****************************************************************************************

!*****************************************************************************************
!>
!  The data is from a polynomial that also satisfies the constraints, so there is
!  a solution that fits the data (to within the rank tolerance used by [[dfc]]).

    subroutine test_consistent()

    integer(ip),parameter :: nd = 15  !! number of data points
    real(wp),dimension(:),allocatable :: x, y, xc, yc, bkpt, coeff
    integer(ip),dimension(:),allocatable :: ider, itype
    integer(ip) :: nord, nint, nc, icase, i, mode
    integer :: nfits, nbad_mode, nbad_fit, nbad_con
    real(wp) :: f, c, err, worst_fit, worst_con, scale

    nfits = 0
    nbad_mode = 0
    nbad_fit = 0
    nbad_con = 0
    worst_fit = 0.0_wp
    worst_con = 0.0_wp
    do nord = 2, 5
        do nint = 3, 7
            do nc = 1, 6
                do icase = 1, 4
                    bkpt = knots(nord, nint)
                    if (mod(icase,2_ip) == 0) bkpt(nord+2) = bkpt(nord+1)  ! double knot
                    ! no data in the first part of the domain
                    x = [(1.0_wp - 0.45_wp*(real(i,wp)-0.5_wp)/real(nd,wp), i = 1, nd)]
                    y = [(poly(x(i),nord,0_ip), i = 1, nd)]
                    ! constraints on different derivatives (0: <=, 1: >=)
                    itype = [(mod(i+icase/2,2_ip), i = 1, nc)]
                    ider  = [(mod(i+icase+nint,nord), i = 1, nc)]
                    xc    = [(mod(0.17_wp*real(i*icase+nint,wp),1.0_wp), i = 1, nc)]
                    if (icase == 3) xc(1) = 1.0_wp
                    yc    = [(poly(xc(i),nord,ider(i)) + &
                              0.1_wp*real((1-2*itype(i))*mod(i,3_ip),wp), i = 1, nc)]
                    call fit(nord, bkpt, x, y, xc, yc, itype+4*ider, coeff, mode)
                    nfits = nfits + 1
                    if (mode /= 0) then
                        nbad_mode = nbad_mode + 1
                        cycle
                    end if
                    err = 0.0_wp
                    do i = 1, nd
                        err = max(err, abs(val(x(i),0_ip,nord,bkpt,coeff)-y(i)))
                    end do
                    worst_fit = max(worst_fit, err)
                    ! (the error isn't always at the rounding level, since dfc uses
                    ! a tolerance of 1.0e-4 to determine the rank)
                    if (err > 1.0e-3_wp) nbad_fit = nbad_fit + 1
                    err = 0.0_wp
                    do i = 1, nc
                        f = val(xc(i),ider(i),nord,bkpt,coeff)
                        c = f - yc(i)
                        if (itype(i) == 1) c = -c
                        scale = (1.0_wp + maxval(abs(coeff)))*real(2*nord*nint,wp)**ider(i)
                        err = max(err, c/scale)
                    end do
                    worst_con = max(worst_con, err)
                    if (err > kind_tol(1.0e-10_wp)) nbad_con = nbad_con + 1
                end do
            end do
        end do
    end do
    write(*,'(A,4(1X,I0),2(1X,ES9.2))') 'consistent: fits, no solution, bad fit, '// &
        'bad constraint, largest errors: ', nfits, nbad_mode, nbad_fit, nbad_con, &
        worst_fit, worst_con
    call check('dfc: a solution is found', nbad_mode == 0)
    call check('dfc: the solution fits the data', nbad_fit == 0)
    call check('dfc: the solution satisfies the constraints', nbad_con == 0)

    end subroutine test_consistent
!*****************************************************************************************

!*****************************************************************************************
!>
!  Constraints that contradict each other, where there is no data.

    subroutine test_contradictory()

    integer(ip),parameter :: nd = 15  !! number of data points
    real(wp),dimension(:),allocatable :: x, y, bkpt, coeff
    integer(ip) :: nord, nint, i, mode
    real(wp) :: a, b
    logical :: ok_value, ok_line

    ok_value = .true.
    ok_line = .true.
    x = [(1.0_wp - 0.45_wp*(real(i,wp)-0.5_wp)/real(nd,wp), i = 1, nd)]
    do nord = 2, 5
        y = [(poly(x(i),nord,0_ip), i = 1, nd)]
        do nint = 3, 7
            bkpt = knots(nord, nint)

            ! value <= 0.9 and >= 1 at the same point
            call fit(nord, bkpt, x, y, [0.1_wp,0.1_wp], [0.9_wp,1.0_wp], &
                     [0_ip,1_ip], coeff, mode)
            if (mode /= 2) ok_value = .false.

            ! f<=0 at both ends of the first interval, and f>=0.1 in the middle,
            ! but the second derivative is >=0 at both ends
            ! (for orders 2 to 4, it is linear in between)
            if (nord > 4) cycle
            a = 0.0_wp
            b = 0.999_wp/real(nint,wp)
            if (nord == 2) then
                call fit(nord, bkpt, x, y, [a,b,0.5_wp*(a+b)], &
                         [0.0_wp,0.0_wp,0.1_wp], [0_ip,0_ip,1_ip], coeff, mode)
            else
                call fit(nord, bkpt, x, y, [a,b,0.5_wp*(a+b),a,b], &
                         [0.0_wp,0.0_wp,0.1_wp,0.0_wp,0.0_wp], &
                         [0_ip,0_ip,1_ip,9_ip,9_ip], coeff, mode)
            end if
            if (mode /= 2) ok_line = .false.
        end do
    end do
    call check('dfc: contradictory values', ok_value)
    call check('dfc: contradictory values and second derivatives', ok_line)

    end subroutine test_contradictory
!*****************************************************************************************

!*****************************************************************************************
!>
!  Equality constraints that are not satisfied by the data, and one that is
!  redundant, which can be in any position:
!
!  * always true: the `nord-1` derivative is equal at two points in the same
!    interval (so, the row of the matrix is all zeros).
!  * a constraint on the `nord-1` derivative that is specified twice.

    subroutine test_redundant()

    integer(ip),parameter :: nd = 60    !! number of data points
    integer(ip),parameter :: nint = 20  !! number of intervals
    integer(ip),parameter :: nc = 4     !! number of constraints
    real(wp),dimension(nd) :: x, y
    real(wp),dimension(nc) :: xc, yc
    integer(ip),dimension(nc) :: nderiv
    real(wp),dimension(:),allocatable :: bkpt, coeff
    integer(ip) :: nord, i, j, k, icase, mode
    real(wp) :: err, tol
    logical :: ok_true, ok_twice

    tol = kind_tol(1.0e-10_wp)
    ok_true = .true.
    ok_twice = .true.
    x = [((real(i,wp)-0.5_wp)/real(nd,wp), i = 1, nd)]
    do nord = 1, 6
        bkpt = knots(nord, nint)
        y = [(poly(x(i),nord,0_ip), i = 1, nd)]
        do icase = 1, 2
            do k = 1, nc  ! position of the redundant one
                j = 0
                do i = 1, nc
                    if (i == k) cycle
                    j = j + 1
                    ! the value at different points (far enough apart that they
                    ! don't have any coefficients in common, for low orders)
                    xc(i) = 0.3_wp*real(j,wp) - 0.23_wp
                    yc(i) = poly(xc(i),nord,0_ip) + 0.1_wp*real(j,wp)
                    nderiv(i) = 2
                end do
                if (icase == 1) then
                    xc(k) = 0.41_wp
                    yc(k) = 0.44_wp
                    nderiv(k) = 3 + 4*(nord-1)
                else
                    ! two that are the same, in the last interval
                    j = mod(k,nc) + 1
                    xc([j,k]) = 0.98_wp
                    yc([j,k]) = poly(0.98_wp,nord,nord-1_ip) + 0.1_wp
                    nderiv([j,k]) = 2 + 4*(nord-1)
                end if
                call fit(nord, bkpt, x, y, xc, yc, nderiv, coeff, mode)
                err = huge(1.0_wp)
                if (mode == 0) then
                    err = 0.0_wp
                    do i = 1, nc
                        if (nderiv(i) == 2) &
                            err = max(err, abs(val(xc(i),0_ip,nord,bkpt,coeff)-yc(i)))
                        if (nderiv(i) == 2 + 4*(nord-1)) &
                            err = max(err, abs(val(xc(i),nord-1_ip,nord,bkpt,coeff)-yc(i)) / &
                                           real(2*nord*nint,wp)**(nord-1))
                    end do
                end if
                if (err > tol) then
                    if (icase == 1) ok_true = .false.
                    if (icase == 2) ok_twice = .false.
                end if
            end do
        end do
    end do
    call check('dfc: an equality constraint that is always true', ok_true)
    call check('dfc: an equality constraint that is specified twice', ok_twice)

    end subroutine test_redundant
!*****************************************************************************************

!*****************************************************************************************
!>
!  Two bounds where there is no data, and a very loose one on the value or the
!  second derivative. The other two must be satisfied to within rounding error.

    subroutine test_loose_bound()

    integer(ip),parameter :: nord = 4  !! spline order
    integer(ip),parameter :: nint = 5  !! number of intervals
    real(wp),parameter :: tol = 100.0_wp*epsilon(1.0_wp)
    real(wp),dimension(3),parameter :: loose = [1.0e3_wp, 1.0_wp/sqrt(epsilon(1.0_wp)), &
                                                0.01_wp/epsilon(1.0_wp)]
    real(wp),dimension(3),parameter :: xc = [0.1_wp, 0.35_wp, 0.25_wp]
    real(wp),dimension(:),allocatable :: bkpt, coeff, x, y
    integer(ip) :: i, j, nd, ider, mode
    real(wp) :: err
    logical :: ok

    bkpt = knots(nord, nint)
    ok = .true.
    do nd = 0, 30, 15  ! number of data points (in the last two intervals)
        x = [(1.0_wp - 0.4_wp*(real(i,wp)-0.5_wp)/real(max(nd,1_ip),wp), i = 1, nd)]
        y = sin(3.0_wp*x)
        do ider = 0, 2, 2
            do j = 1, size(loose)
                ! f(xc(1))<=0.5, f(xc(2))>=1
                call fit(nord, bkpt, x, y, xc, [0.5_wp,1.0_wp,loose(j)], &
                         [0_ip,1_ip,4*ider], coeff, mode)
                if (mode == 0) then
                    err = max(val(xc(1),0_ip,nord,bkpt,coeff) - 0.5_wp, &
                              1.0_wp - val(xc(2),0_ip,nord,bkpt,coeff))
                    if (err > tol) ok = .false.
                else
                    ok = .false.
                end if
            end do
        end do
    end do
    call check('dfc: a very loose bound', ok)

    end subroutine test_loose_bound
!*****************************************************************************************

    end program bspline_dfc_constraints_test
!*****************************************************************************************
