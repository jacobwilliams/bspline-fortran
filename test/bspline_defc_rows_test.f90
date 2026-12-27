!*****************************************************************************************
!>
!  Tests for [[defc]] and [[dfc]] with many data points, so that the rows of the
!  least squares problem are processed in several blocks (the working array
!  only holds a few more rows than the number of coefficients).
!
!  * Order 1 (piecewise constant): the coefficients are the means of the data
!    in each interval.
!  * A polynomial of degree `nord-1` is reproduced for orders 1 to 8, with all
!    the data in one call, or accumulated in two calls (`mdein=2`, `mode=3`).
!  * Data in only some of the intervals, with constraints in the others.
!
!  Compile with bounds checking to also check the rows of the working array.

    program bspline_defc_rows_test

    use bspline_module
    use bspline_kinds_module, only: wp, ip
    use, intrinsic :: iso_fortran_env, only: real64

    implicit none

    integer :: nfail   !! number of failed checks
    integer :: ncheck  !! number of checks

    nfail = 0
    ncheck = 0

    call test_means()
    call test_polynomial()
    call test_gaps()

    write(*,*) ''
    write(*,*) ncheck, ' checks'
    if (nfail > 0) then
        write(*,*) nfail, ' checks FAILED'
        error stop 'defc rows test failed'
    else
        write(*,*) 'all defc rows tests PASSED'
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
!  A polynomial of degree `nord-1`.

    pure elemental function poly(x, nord) result(f)

    real(wp),intent(in)    :: x     !! abscissa
    integer(ip),intent(in) :: nord  !! spline order
    real(wp) :: f

    integer(ip) :: j  !! counter

    f = 1.0_wp
    do j = 1, nord-1
        f = 1.0_wp - f*(x-0.3_wp)
    end do

    end function poly
!*****************************************************************************************

!*****************************************************************************************
!>
!  The largest error in a spline that should be equal to [[poly]].

    function max_error(nord, bkpt, coeff) result(err)

    integer(ip),intent(in) :: nord            !! spline order
    real(wp),dimension(:),intent(in) :: bkpt  !! knots
    real(wp),dimension(:),intent(in) :: coeff !! coefficients
    real(wp) :: err

    integer(ip) :: i, iflag, inbvx
    real(wp) :: x, f
    real(wp),dimension(3*nord) :: w0

    err = 0.0_wp
    inbvx = 1
    do i = 0, 200
        x = real(i,wp)/200.0_wp
        call db1val(x,0_ip,bkpt,size(coeff,kind=ip),nord,coeff,f,iflag,inbvx,w0)
        if (iflag /= 0) then
            err = huge(1.0_wp)
            return
        end if
        err = max(err, abs(f-poly(x,nord)))
    end do

    end function max_error
!*****************************************************************************************

!*****************************************************************************************
!>
!  Call [[defc]], either once, or twice with half of the points each (`ncall`).

    subroutine fit_defc(nord, bkpt, x, y, ncall, coeff, ok)

    integer(ip),intent(in) :: nord            !! spline order
    real(wp),dimension(:),intent(in) :: bkpt  !! knots
    real(wp),dimension(:),intent(in) :: x, y  !! data
    integer(ip),intent(in) :: ncall           !! number of calls (1 or 2)
    real(wp),dimension(:),allocatable,intent(out) :: coeff  !! coefficients
    logical,intent(out) :: ok                 !! if there is a solution

    integer(ip) :: nbkpt, nd, nh, lw, mdeout
    real(wp),dimension(:),allocatable :: w, sd

    nbkpt = size(bkpt,kind=ip)
    nd = size(x,kind=ip)
    allocate(coeff(nbkpt-nord), sd(nd))
    sd = 0.0_wp
    lw = (nbkpt-nord+3)*(nord+1) + (nbkpt+1)*(nord+1) + 2*max(nd,nbkpt) + nbkpt + nord**2
    allocate(w(lw))
    w = 0.0_wp
    if (ncall == 1) then
        call defc(nd,x,y,sd,nord,nbkpt,bkpt,1_ip,mdeout,coeff,lw,w)
    else
        nh = nd/2
        call defc(nh,x(1:nh),y(1:nh),sd(1:nh),nord,nbkpt,bkpt,1_ip,mdeout,coeff,lw,w)
        call defc(nd-nh,x(nh+1:nd),y(nh+1:nd),sd(nh+1:nd),nord,nbkpt,bkpt,2_ip,mdeout,coeff,lw,w)
    end if
    ok = mdeout == 1

    end subroutine fit_defc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Call [[dfc]] with equality constraints on the value.

    subroutine fit_dfc(nord, bkpt, x, y, xconst, yconst, coeff, ok)

    integer(ip),intent(in) :: nord            !! spline order
    real(wp),dimension(:),intent(in) :: bkpt  !! knots
    real(wp),dimension(:),intent(in) :: x, y  !! data
    real(wp),dimension(:),intent(in) :: xconst, yconst  !! constraints
    real(wp),dimension(:),allocatable,intent(out) :: coeff  !! coefficients
    logical,intent(out) :: ok                 !! if there is a solution

    integer(ip) :: nbkpt, nd, nc, l, lw, iw1, mode
    real(wp),dimension(:),allocatable :: w, sd
    integer(ip),dimension(:),allocatable :: iw, nderiv

    nbkpt = size(bkpt,kind=ip)
    nd = size(x,kind=ip)
    nc = size(xconst,kind=ip)
    allocate(coeff(nbkpt-nord), sd(nd), nderiv(nc))
    sd = 0.0_wp
    nderiv = 2  ! value (0th derivative) is equal to yconst
    l = nbkpt-nord+1
    iw1 = 2*l
    lw = (nbkpt-nord+3)*(nord+1) + 2*max(nd,nbkpt) + nbkpt + nord**2 + &
         (l+nc)*l + 2*(nc+l) + l + 2*(l+6)
    allocate(w(lw), iw(iw1))
    w = 0.0_wp
    iw = 0
    iw(1) = lw
    iw(2) = iw1
    mode = 1
    call dfc(nd,x,y,sd,nord,nbkpt,bkpt,nc,xconst,yconst,nderiv,mode,coeff,w,iw)
    ok = mode == 0

    end subroutine fit_dfc
!*****************************************************************************************

!*****************************************************************************************
!>
!  Order 1: the coefficients are the means of the data in each interval.

    subroutine test_means()

    integer(ip),parameter :: nint = 4  !! number of intervals
    integer(ip),parameter :: nd = 60   !! number of data points
    real(wp),dimension(nd) :: x, y
    real(wp),dimension(nint) :: means
    real(wp),dimension(:),allocatable :: coeff
    real(wp),dimension(0) :: none
    integer(ip) :: i, ncall
    logical :: ok

    x = [((real(i,wp)-0.5_wp)/real(nd,wp), i = 1, nd)]
    y = x**2
    do i = 1, nint
        means(i) = sum(y((i-1)*nd/nint+1:i*nd/nint)) / real(nd/nint,wp)
    end do
    do ncall = 1, 2
        call fit_defc(1_ip, knots(1_ip,nint), x, y, ncall, coeff, ok)
        if (ok) ok = maxval(abs(coeff-means)) <= kind_tol(1.0e-14_wp)
        call check('defc, order 1: means of the data', ok)
    end do
    call fit_dfc(1_ip, knots(1_ip,nint), x, y, none, none, coeff, ok)
    if (ok) ok = maxval(abs(coeff-means)) <= kind_tol(1.0e-14_wp)
    call check('dfc, order 1: means of the data', ok)

    end subroutine test_means
!*****************************************************************************************

!*****************************************************************************************
!>
!  A polynomial is reproduced, for different numbers of intervals and points.

    subroutine test_polynomial()

    integer(ip) :: nord, nint, nd, ncall, i
    real(wp),dimension(:),allocatable :: x, y, coeff, bkpt
    real(wp),dimension(0) :: none
    logical :: ok, ok_defc, ok_dfc

    do nord = 1, 8
        ok_defc = .true.
        ok_dfc = .true.
        do nint = 1, 9
            nd = 23*nint + 40
            bkpt = knots(nord, nint)
            x = [((real(i,wp)-0.5_wp)/real(nd,wp), i = 1, nd)]
            y = poly(x, nord)
            do ncall = 1, 2
                ! (for two calls, use the odd points, and then the even points)
                if (ncall == 2) then
                    x = [x(1:nd:2), x(2:nd:2)]
                    y = [y(1:nd:2), y(2:nd:2)]
                end if
                call fit_defc(nord, bkpt, x, y, ncall, coeff, ok)
                if (ok) ok = max_error(nord, bkpt, coeff) <= kind_tol(1.0e-11_wp)
                if (.not. ok) ok_defc = .false.
            end do
            call fit_dfc(nord, bkpt, x, y, none, none, coeff, ok)
            if (ok) ok = max_error(nord, bkpt, coeff) <= kind_tol(1.0e-11_wp)
            if (.not. ok) ok_dfc = .false.
        end do
        call check('defc: polynomial of degree nord-1 is reproduced', ok_defc)
        call check('dfc: polynomial of degree nord-1 is reproduced', ok_dfc)
    end do

    end subroutine test_polynomial
!*****************************************************************************************

!*****************************************************************************************
!>
!  [[dfc]] with many points in the first and/or last interval, and constraints at
!  `nord` points in each of the others, that determine the spline there.
!  The polynomial is still reproduced.

    subroutine test_gaps()

    integer(ip),parameter :: nint = 12  !! number of intervals
    integer(ip),parameter :: nd = 80    !! number of data points in an interval
    integer(ip) :: nord, icase, i
    real(wp),dimension(:),allocatable :: x, y, u, xc, yc, coeff, bkpt
    real(wp) :: err, worst
    logical :: ok, all_ok

    u = [((real(i,wp)-0.5_wp)/real(nd,wp)/real(nint,wp), i = 1, nd)]
    worst = 0.0_wp
    do nord = 1, 6
        bkpt = knots(nord, nint)
        ! one constraint for each coefficient, except the last one:
        ! at the average of the knots (order 1: in the middle of the interval)
        if (nord == 1) then
            xc = [((real(i,wp)-0.5_wp)/real(nint,wp), i = 1, nint-1)]
        else
            xc = [(sum(bkpt(i+1:i+nord-1))/real(nord-1,wp), i = 1, nint+nord-2)]
        end if
        yc = poly(xc, nord)
        all_ok = .true.
        do icase = 1, 2
            if (icase == 1) then
                x = u + real(nint-1,wp)/real(nint,wp)       ! last interval
            else
                x = [u(1:5), u + real(nint-1,wp)/real(nint,wp)]  ! first and last
            end if
            y = poly(x, nord)
            call fit_dfc(nord, bkpt, x, y, xc, yc, coeff, ok)
            if (ok) then
                err = max_error(nord, bkpt, coeff)
                worst = max(worst, err)
                ok = err <= kind_tol(1.0e-11_wp)
            end if
            if (.not. ok) all_ok = .false.
        end do
        call check('dfc: data with a gap', all_ok)
    end do
    write(*,'(A,ES10.2)') 'data with a gap: largest error: ', worst

    end subroutine test_gaps
!*****************************************************************************************

    end program bspline_defc_rows_test
!*****************************************************************************************
