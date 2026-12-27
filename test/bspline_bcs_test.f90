!*****************************************************************************************
!>
!  Tests for 1D interpolation with any number of derivative boundary
!  conditions at each end (issue #113): [[db1ink]] with arrays `ibcl`, `ibcr`,
!  `fbcl`, `fbcr` (single and multiple outputs), and the corresponding
!  [[bspline_1d]] methods and constructors.
!
!  * One condition at each end gives the same spline as before
!    (the scalar versions, and coefficients from version 8.0.0).
!  * A polynomial of degree `k-1` is reproduced for every number of conditions
!    at each end (`0` to `(k-1)/2`), for every knot option.
!  * The specified derivatives are reproduced at the ends.
!  * The error in the end intervals is \( O(h^k) \), and smaller with more conditions.
!  * A natural quintic (3rd and 4th derivatives zero at the ends).
!  * Comparison with SciPy's `make_interp_spline` (see `scipy_bcs_reference.py`).
!  * The multiple-output version and the object-oriented interface give the
!    same coefficients as the single-output subroutine.
!  * Invalid inputs give the right error codes (including two points at an end
!    that are too close together, and an order that is too large to allocate).

    program bspline_bcs_test

    use bspline_module
    use bspline_kinds_module, only: wp, ip
    use, intrinsic :: iso_fortran_env, only: real64

    implicit none

    integer :: nfail   !! number of failed checks
    integer :: ncheck  !! number of checks
    integer :: nseed   !! size of the random seed
    integer,dimension(:),allocatable :: seed  !! random seed

    nfail = 0
    ncheck = 0
    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed = 113
    call random_seed(put=seed)

    call test_one_condition()
    call test_polynomial()
    call test_end_derivatives()
    call test_convergence()
    call test_natural_quintic()
    call test_scipy()
    call test_multi()
    call test_oo()
    call test_errors()
    call test_close_points()
    call test_invalid_order()

    write(*,*) ''
    write(*,*) ncheck, ' checks'
    if (nfail > 0) then
        write(*,*) nfail, ' checks FAILED'
        error stop 'boundary condition test failed'
    else
        write(*,*) 'all boundary condition tests PASSED'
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
!  True if two arrays have the same size and values.

    pure function same_values(a, b) result(same)

    real(wp),dimension(:),intent(in) :: a, b  !! the arrays to compare
    logical :: same

    same = .false.
    if (size(a) == size(b)) same = all(a == b)

    end function same_values
!*****************************************************************************************

!*****************************************************************************************
!>
!  A strictly increasing grid of `n` points from `a` to `b` with random spacing.

    function grid(n, a, b) result(x)

    integer(ip),intent(in) :: n  !! number of points
    real(wp),intent(in)    :: a  !! first point
    real(wp),intent(in)    :: b  !! last point
    real(wp),dimension(n)  :: x  !! the grid

    integer(ip) :: i  !! counter
    real(wp) :: u     !! random number

    x(1) = 0.0_wp
    do i = 2, n
        call random_number(u)
        x(i) = x(i-1) + 0.5_wp + u
    end do
    x = a + (b-a) * x / x(n)
    x(n) = b

    end function grid
!*****************************************************************************************

!*****************************************************************************************
!>
!  The `d`-th derivative of the polynomial `sum(c(j) * x**(j-1))`.

    pure function poly(c, x, d) result(v)

    real(wp),dimension(:),intent(in) :: c  !! coefficients
    real(wp),intent(in)              :: x  !! abscissa
    integer(ip),intent(in)           :: d  !! derivative order
    real(wp)                         :: v  !! the value

    integer(ip) :: j, p  !! counters
    real(wp) :: fac      !! falling factorial

    v = 0.0_wp
    do j = d+1, size(c,kind=ip)
        fac = 1.0_wp
        do p = j-d, j-1
            fac = fac * real(p,wp)
        end do
        v = v + c(j) * fac * x**(j-1-d)
    end do

    end function poly
!*****************************************************************************************

!*****************************************************************************************
!>
!  Relative tolerance for the `d`-th derivative of a spline. The error in the
!  higher derivatives grows quickly with `d` when there are derivative conditions
!  of high order at the ends (this is the conditioning of the problem: SciPy's
!  `make_interp_spline` gives similar errors).

    pure function dtol(d) result(tol)

    integer(ip),intent(in) :: d  !! derivative order
    real(wp) :: tol              !! relative tolerance

    tol = kind_tol(1.0e-12_wp) * 25.0_wp**d

    end function dtol
!*****************************************************************************************

!*****************************************************************************************
!>
!  End knots for `kntopt = 3`.

    subroutine end_knots(x, k, tleft, tright)

    real(wp),dimension(:),intent(in) :: x  !! data abscissae
    integer(ip),intent(in) :: k            !! spline order
    real(wp),dimension(:),allocatable,intent(out) :: tleft   !! the first `k-1` knots
    real(wp),dimension(:),allocatable,intent(out) :: tright  !! the last `k-1` knots

    integer(ip) :: i  !! counter

    tleft  = [(x(1) - 0.5_wp*real(k-i,wp), i = 1, k-1)]
    tright = [(x(size(x)) + 0.5_wp*real(i,wp), i = 1, k-1)]

    end subroutine end_knots
!*****************************************************************************************

!*****************************************************************************************
!>
!  Fit a spline with the given boundary conditions (using the generic [[db1ink]]).
!  `kntopt = 3` uses the end knots from [[end_knots]].

    subroutine fit(x, f, k, ibcl, ibcr, fbcl, fbcr, kntopt, tx, bc, iflag)

    real(wp),dimension(:),intent(in)    :: x, f        !! data
    integer(ip),intent(in)              :: k           !! spline order
    integer(ip),dimension(:),intent(in) :: ibcl, ibcr  !! derivative orders
    real(wp),dimension(:),intent(in)    :: fbcl, fbcr  !! derivative values
    integer(ip),intent(in)              :: kntopt      !! knot option (1, 2, or 3)
    real(wp),dimension(:),allocatable,intent(out) :: tx  !! knots
    real(wp),dimension(:),allocatable,intent(out) :: bc  !! coefficients
    integer(ip),intent(out)             :: iflag       !! status flag

    integer(ip) :: nx, n  !! number of points and coefficients
    real(wp),dimension(:),allocatable :: tleft, tright  !! end knots

    nx = size(x,kind=ip)
    n = nx + size(ibcl,kind=ip) + size(ibcr,kind=ip)
    allocate(tx(n+k), bc(n))
    if (kntopt == 3) then
        call end_knots(x, k, tleft, tright)
        call db1ink(x,nx,f,k,ibcl,ibcr,fbcl,fbcr,tleft,tright,tx,bc,iflag)
    else
        call db1ink(x,nx,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,tx,bc,iflag)
    end if

    end subroutine fit
!*****************************************************************************************

!*****************************************************************************************
!>
!  Evaluate a spline from [[fit]] (or its derivative) with [[db1val]].

    function val(xval, idx, tx, bc, k) result(f)

    real(wp),intent(in)              :: xval    !! abscissa
    integer(ip),intent(in)           :: idx     !! derivative order
    real(wp),dimension(:),intent(in) :: tx, bc  !! knots and coefficients
    integer(ip),intent(in)           :: k       !! spline order
    real(wp)                         :: f       !! the value

    integer(ip) :: iflag, inbvx  !! status flag and search state
    real(wp),dimension(3*k) :: w0  !! work array

    inbvx = 1
    call db1val(xval,idx,tx,size(bc,kind=ip),k,bc,f,iflag,inbvx,w0)
    if (iflag /= 0) then
        write(*,*) 'db1val error: ', iflag
        f = huge(1.0_wp)
    end if

    end function val
!*****************************************************************************************

!*****************************************************************************************
!>
!  Derivative orders for `m` conditions: the lowest (`opt=1`), the highest
!  (`opt=2`), or a random set (`opt=3`) of distinct orders in `1..k-1`.

    function orders(m, k, opt) result(ib)

    integer(ip),intent(in) :: m, k, opt  !! number of conditions, spline order, option
    integer(ip),dimension(m) :: ib       !! the orders

    integer(ip),dimension(k-1) :: perm  !! permutation of `1..k-1`
    integer(ip) :: i, j, itmp  !! counters and temporary
    real(wp) :: u  !! random number

    select case (opt)
    case (1)
        ib = [(i, i = 1, m)]
    case (2)
        ib = [(k-i, i = 1, m)]
    case default
        perm = [(i, i = 1, k-1)]
        do i = k-1, 2, -1
            call random_number(u)
            j = 1 + int(u*real(i,wp), ip)
            itmp = perm(i); perm(i) = perm(j); perm(j) = itmp
        end do
        ib = perm(1:m)
    end select

    end function orders
!*****************************************************************************************

!*****************************************************************************************
!>
!  One condition at each end: the array version gives the same spline as the
!  scalar version, and the same coefficients as version 8.0.0.

    subroutine test_one_condition()

    integer(ip),parameter :: nd = 9  !! number of data points
    real(wp),dimension(:),allocatable :: x, f, tx1, bc1, tx2, bc2, tleft, tright, ref
    integer(ip) :: i, k, ibcl, ibcr, kntopt, iflag1, iflag2, icase
    real(wp) :: fl, fr
    logical :: same, ok

    ! all orders, all knot options: scalar vs array
    same = .true.
    do k = 3, 8
        do kntopt = 1, 3
            do ibcl = 1, k-1
                ibcr = k - ibcl
                x = grid(nd, -1.0_wp, 2.0_wp)
                f = cos(x) + x
                call random_number(fl)
                call random_number(fr)
                if (allocated(tx1)) deallocate(tx1, bc1)
                allocate(tx1(nd+2+k), bc1(nd+2))
                if (kntopt == 3) then
                    call end_knots(x, k, tleft, tright)
                    call db1ink(x,nd,f,k,ibcl,ibcr,fl,fr,tleft,tright,tx1,bc1,iflag1)
                else
                    call db1ink(x,nd,f,k,ibcl,ibcr,fl,fr,kntopt,tx1,bc1,iflag1)
                end if
                call fit(x,f,k,[ibcl],[ibcr],[fl],[fr],kntopt,tx2,bc2,iflag2)
                ok = .false.
                if (iflag1==0 .and. iflag2==0) ok = same_values(tx1,tx2) .and. same_values(bc1,bc2)
                if (.not. ok) then
                    write(*,*) 'k, kntopt, ibcl = ', k, kntopt, ibcl, ' iflag = ', iflag1, iflag2
                    same = .false.
                end if
            end do
        end do
    end do
    call check('one condition: scalar and array versions are the same', same)

    ! coefficients from version 8.0.0 (computed with the original dbint4)
    x = [(real(i-1,wp)**1.3_wp*0.4_wp, i = 1, nd)]
    f = sin(2.0_wp*x) + 0.1_wp*x**2
    do icase = 1, 3
        select case (icase)
        case (1)
            k = 4; ibcl = 1; ibcr = 2; kntopt = 1
            ref = [0.00000000000000000E+000_wp, 6.66666666666666657E-002_wp, 1.07537116930003518E+000_wp, &
                   1.21649945041791741E+000_wp,-3.66568442986144050E-002_wp,-9.06531327106216311E-001_wp, &
                   1.37813442086907445E+000_wp, 3.27115885597538281E+000_wp, 1.28455397721693765E+000_wp, &
                   2.55789163846602818E+000_wp, 2.98185570717564286E+000_wp]
        case (2)
            k = 5; ibcl = 2; ibcr = 1; kntopt = 2
            ref = [-9.77468623121766744E-001_wp,-9.55709221073143600E-001_wp, 9.15751074675072774E-001_wp, &
                    1.39842575237423539E+000_wp,-1.59921781689583764E-001_wp,-1.03128710521991374E+000_wp, &
                    1.40366010657371776E+000_wp, 4.10284493381433357E+000_wp,-1.57286632376284885E+000_wp, &
                    1.26674915174942626E+001_wp,-3.66227467538817493E+001_wp]
        case (3)
            k = 6; ibcl = 3; ibcr = 4; kntopt = 3
            ref = [-3.23865007429114282E+000_wp,-7.44294720037147584E-001_wp, 5.35240515601684286E-001_wp, &
                    1.83790795138900176E+000_wp,-1.33412247696551856E-001_wp,-1.25337308167642614E+000_wp, &
                    2.36265427353035484E+000_wp, 3.98381245385984428E+000_wp, 2.46121029241495953E-001_wp, &
                    1.82573993294206205E+000_wp, 1.33257811481823758E+001_wp]
        end select
        call fit(x,f,k,[ibcl],[ibcr],[0.5_wp],[-1.5_wp],kntopt,tx2,bc2,iflag2)
        ok = .false.
        if (iflag2==0) ok = maxval(abs(bc2-ref)) <= kind_tol(1.0e-12_wp)*maxval(abs(ref))
        call check('one condition: same as version 8.0.0', ok)
    end do

    end subroutine test_one_condition
!*****************************************************************************************

!*****************************************************************************************
!>
!  A polynomial of degree `k-1` is reproduced (values and derivatives), for any
!  numbers of conditions at the ends, any orders, and any knot option.
!  Also checks the minimum number of points (`nx+nl+nr = k`, `nx >= 2`).

    subroutine test_polynomial()

    real(wp),dimension(:),allocatable :: x, f, c, tx, bc, fbcl, fbcr, xe
    integer(ip),dimension(:),allocatable :: ibcl, ibcr
    integer(ip) :: k, nl, nr, kntopt, opt, nd, i, d, iflag, isize, nbad, ncase
    real(wp) :: err, scale, worst

    nbad = 0
    ncase = 0
    worst = 0.0_wp
    do k = 3, 8
        do nl = 0, (k-1)/2
            do nr = 0, (k-1)/2
                do kntopt = 1, 3
                    do opt = 1, 3
                        do isize = 1, 2
                            if (isize == 1) then
                                ! smallest number of points (n = k for nx > 2): a single polynomial
                                ! piece. only the lowest orders, since other combinations can be
                                ! singular (e.g., the derivative of order k-1 at both ends).
                                if (opt /= 1) cycle
                                nd = max(2_ip, k-nl-nr)
                            else
                                nd = k + 4
                            end if
                            ibcl = orders(nl, k, opt)
                            ibcr = orders(nr, k, opt)
                            allocate(c(k))
                            call random_number(c)
                            c = 2.0_wp*c - 1.0_wp
                            x = grid(nd, -1.0_wp, 1.5_wp)
                            f = [(poly(c, x(i), 0_ip), i = 1, nd)]
                            fbcl = [(poly(c, x(1), ibcl(i)), i = 1, nl)]
                            fbcr = [(poly(c, x(nd), ibcr(i)), i = 1, nr)]
                            call fit(x,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,tx,bc,iflag)
                            ncase = ncase + 1
                            err = 0.0_wp  ! error relative to the tolerance
                            if (iflag == 0) then
                                xe = [x, (x(1) + (x(nd)-x(1))*real(i,wp)/97.0_wp, i = 1, 96)]
                                do d = 0, k-1
                                    scale = 1.0_wp
                                    do i = 1, size(xe)
                                        scale = max(scale, abs(poly(c, xe(i), d)))
                                    end do
                                    do i = 1, size(xe)
                                        err = max(err, abs(val(xe(i),d,tx,bc,k) - poly(c,xe(i),d)) / &
                                                       (scale * dtol(d)))
                                    end do
                                end do
                            end if
                            worst = max(worst, err)
                            if (iflag /= 0 .or. err > 1.0_wp) then
                                nbad = nbad + 1
                                write(*,'(A,*(1X,I0))') 'polynomial: k, nd, kntopt, ibcl, ibcr = ', &
                                                         k, nd, kntopt, ibcl, ibcr
                                write(*,*) '  iflag = ', iflag, ' error/tolerance = ', err
                            end if
                            deallocate(c)
                        end do
                    end do
                end do
            end do
        end do
    end do
    write(*,'(A,I0,A,ES10.2)') 'polynomial reproduction: ', ncase, &
                               ' cases, largest error/tolerance: ', worst
    call check('polynomial of degree k-1 is reproduced', nbad == 0)

    end subroutine test_polynomial
!*****************************************************************************************

!*****************************************************************************************
!>
!  For non-polynomial data, the spline interpolates the data and has the
!  specified derivatives at the ends.

    subroutine test_end_derivatives()

    integer(ip),parameter :: nd = 15  !! number of data points
    real(wp),dimension(:),allocatable :: x, f, tx, bc, fbcl, fbcr
    integer(ip),dimension(:),allocatable :: ibcl, ibcr
    integer(ip) :: k, nl, nr, kntopt, i, iflag, nbad
    real(wp) :: err, worst

    nbad = 0
    worst = 0.0_wp
    do k = 3, 8
        do nl = 0, (k-1)/2
            do nr = 0, (k-1)/2
                do kntopt = 1, 3
                    ibcl = orders(nl, k, 3_ip)
                    ibcr = orders(nr, k, 3_ip)
                    x = grid(nd, 0.0_wp, 3.0_wp)
                    f = exp(-x) * sin(4.0_wp*x)
                    allocate(fbcl(nl), fbcr(nr))
                    call random_number(fbcl)
                    call random_number(fbcr)
                    fbcl = 4.0_wp*fbcl - 2.0_wp
                    fbcr = 4.0_wp*fbcr - 2.0_wp
                    call fit(x,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,tx,bc,iflag)
                    err = 0.0_wp  ! error relative to the tolerance
                    if (iflag == 0) then
                        do i = 1, nd
                            err = max(err, abs(val(x(i),0_ip,tx,bc,k) - f(i)) / dtol(0_ip))
                        end do
                        do i = 1, nl
                            err = max(err, abs(val(x(1),ibcl(i),tx,bc,k) - fbcl(i)) / &
                                           (dscale(x,tx,bc,k,ibcl(i)) * dtol(ibcl(i))))
                        end do
                        do i = 1, nr
                            err = max(err, abs(val(x(nd),ibcr(i),tx,bc,k) - fbcr(i)) / &
                                           (dscale(x,tx,bc,k,ibcr(i)) * dtol(ibcr(i))))
                        end do
                    end if
                    worst = max(worst, err)
                    if (iflag /= 0 .or. err > 1.0_wp) then
                        nbad = nbad + 1
                        write(*,'(A,*(1X,I0))') 'end derivatives: k, kntopt, ibcl, ibcr = ', &
                                                 k, kntopt, ibcl, ibcr
                        write(*,*) '  iflag = ', iflag, ' error/tolerance = ', err
                    end if
                    deallocate(fbcl, fbcr)
                end do
            end do
        end do
    end do
    write(*,'(A,ES10.2)') 'end derivatives: largest error/tolerance: ', worst
    call check('data and end derivatives are reproduced', nbad == 0)

    end subroutine test_end_derivatives
!*****************************************************************************************

!*****************************************************************************************
!>
!  The size of the `d`-th derivative of a spline (the largest value at the data points).

    function dscale(x, tx, bc, k, d) result(s)

    real(wp),dimension(:),intent(in) :: x       !! data abscissae
    real(wp),dimension(:),intent(in) :: tx, bc  !! knots and coefficients
    integer(ip),intent(in) :: k  !! spline order
    integer(ip),intent(in) :: d  !! derivative order
    real(wp) :: s

    integer(ip) :: j  !! counter

    s = 1.0_wp
    do j = 1, size(x,kind=ip)
        s = max(s, abs(val(x(j),d,tx,bc,k)))
    end do

    end function dscale
!*****************************************************************************************

!*****************************************************************************************
!>
!  The error in the end intervals is \( O(h^k) \) with exact derivatives at the ends
!  (`(k-1)/2` of them, the lowest orders), and it is smaller than with fewer conditions.

    subroutine test_convergence()

    integer(ip),parameter :: nlev = 4  !! number of grid refinements
    real(wp),parameter :: err_round = 100.0_wp*epsilon(1.0_wp)
        !! errors smaller than this are mostly rounding errors (the function values are about 1)
    integer(ip),dimension(:),allocatable :: ib
    real(wp),dimension(nlev) :: err  !! maximum error in the end intervals
    real(wp),dimension(0:2) :: err_m !! error with `m` conditions at each end (`k=6`)
    integer(ip) :: k, m, nd, lev, last, i, iflag, nl
    integer(ip),dimension(3),parameter :: ks = [4, 6, 8]  !! orders to test
    real(wp) :: rate
    logical :: ok  !! if all the fits worked

    do i = 1, size(ks)
        k = ks(i)
        nl = (k-1)/2
        ib = [(m, m = 1, nl)]
        ok = .true.
        do lev = 1, nlev
            nd = 8 * 2**(lev-1) + 1
            call test_fun(nd, ib, k, err(lev), iflag)
            if (iflag /= 0) ok = .false.
        end do
        call check('convergence: fits', ok)
        if (.not. ok) cycle
        write(*,'(A,I0,A,*(ES10.2))') 'end-interval error, k=', k, ': ', err
        ! the rate, from the finest grid with an error larger than the rounding error
        last = 0
        do lev = 1, nlev
            if (err(lev) > err_round) last = lev
        end do
        if (last > 1) then
            rate = log(err(last-1)/err(last)) / log(2.0_wp)
            write(*,'(A,F6.2)') '   rate = ', rate
            call check('end-interval error is O(h**k)', rate > real(k,wp) - 0.5_wp)
        else
            write(*,'(A)') '   only rounding error after the first grid'
        end if
    end do

    ! quintic: more conditions give a smaller error in the end intervals
    k = 6
    ok = .true.
    do m = 0, 2
        ib = [(i, i = 1, m)]
        call test_fun(21_ip, ib, k, err_m(m), iflag)
        if (iflag /= 0) ok = .false.
    end do
    call check('convergence: fits with 0-2 conditions', ok)
    if (ok) then
        write(*,'(A,*(ES10.2))') 'end-interval error, k=6, 0-2 conditions: ', err_m
        do m = 1, 2
            call check('more conditions give a smaller end-interval error', &
                       err_m(m) < max(0.2_wp*err_m(m-1), err_round))
        end do
    end if

    end subroutine test_convergence
!*****************************************************************************************

!*****************************************************************************************
!>
!  Fit `sin(3x)` on `[0,2]` (`nd` equally spaced points) with exact derivatives
!  `ib` at both ends, and return the maximum error in the first and last intervals
!  (which is only valid if `iflag = 0`).

    subroutine test_fun(nd, ib, k, err, iflag)

    integer(ip),intent(in) :: nd  !! number of points
    integer(ip),dimension(:),intent(in) :: ib  !! derivative orders
    integer(ip),intent(in) :: k       !! spline order
    real(wp),intent(out) :: err       !! maximum error
    integer(ip),intent(out) :: iflag  !! status flag

    real(wp),dimension(:),allocatable :: x, f, tx, bc, fbcl, fbcr
    integer(ip) :: j  !! counter
    real(wp) :: xv    !! evaluation point

    x = [(2.0_wp*real(j-1,wp)/real(nd-1,wp), j = 1, nd)]
    f = sin(3.0_wp*x)
    fbcl = [(dsin3(x(1), ib(j)), j = 1, size(ib))]
    fbcr = [(dsin3(x(nd), ib(j)), j = 1, size(ib))]
    call fit(x,f,k,ib,ib,fbcl,fbcr,1_ip,tx,bc,iflag)
    err = 0.0_wp
    if (iflag /= 0) return
    do j = 0, 100
        xv = x(1) + (x(2)-x(1)) * real(j,wp)/100.0_wp
        err = max(err, abs(val(xv,0_ip,tx,bc,k) - sin(3.0_wp*xv)))
        xv = x(nd-1) + (x(nd)-x(nd-1)) * real(j,wp)/100.0_wp
        err = max(err, abs(val(xv,0_ip,tx,bc,k) - sin(3.0_wp*xv)))
    end do

    end subroutine test_fun
!*****************************************************************************************

!*****************************************************************************************
!>
!  The `d`-th derivative of `sin(3x)`.

    pure function dsin3(x, d) result(v)

    real(wp),intent(in) :: x
    integer(ip),intent(in) :: d
    real(wp) :: v

    v = 3.0_wp**d * sin(3.0_wp*x + real(d,wp)*acos(-1.0_wp)/2.0_wp)

    end function dsin3
!*****************************************************************************************

!*****************************************************************************************
!>
!  Natural quintic spline: 3rd and 4th derivatives are zero at the ends.

    subroutine test_natural_quintic()

    integer(ip),parameter :: nd = 12  !! number of data points
    integer(ip),parameter :: k = 6    !! quintic
    real(wp),dimension(:),allocatable :: x, f, tx, bc
    integer(ip) :: iflag, d, kntopt
    real(wp) :: err, scale

    do kntopt = 1, 3
        x = grid(nd, 0.0_wp, 5.0_wp)
        f = sin(x) + 0.1_wp*x**3
        call fit(x,f,k,[3_ip,4_ip],[3_ip,4_ip],[0.0_wp,0.0_wp],[0.0_wp,0.0_wp],kntopt,tx,bc,iflag)
        call check('natural quintic: fit', iflag==0)
        if (iflag /= 0) cycle
        err = 0.0_wp
        scale = maxval(abs(bc))
        do d = 3, 4
            err = max(err, abs(val(x(1),d,tx,bc,k)), abs(val(x(nd),d,tx,bc,k)))
        end do
        call check('natural quintic: 3rd and 4th derivatives are zero at the ends', &
                   err <= kind_tol(1.0e-10_wp)*scale)
    end do

    end subroutine test_natural_quintic
!*****************************************************************************************

!*****************************************************************************************
!>
!  Comparison with SciPy's `make_interp_spline` (`bc_type` with lists of
!  derivative conditions). The reference values are from `scipy_bcs_reference.py`.

    subroutine test_scipy()

    ! generated by test/scipy_bcs_reference.py
    ! (SciPy 1.18.1, NumPy 2.5.4)
    call check_scipy('cubic, 1st derivatives', 4_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [1_ip], &
        [2.50000000000000000e+00_wp], &
        [1_ip], &
        [-1.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &2.11734318841675151e-01_wp,4.34288273640697220e-01_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &1.84194622333176050e+00_wp,2.12794760754490930e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [7.05519450733063134e-18_wp,1.76445265701395959e-01_wp, &
            &5.38260550597827292e-01_wp,8.60732689468944656e-01_wp, &
            &1.03678340860779428e+00_wp,1.55766727957321227e+00_wp, &
            &1.44055011775577002e+00_wp,9.72564623145564022e-01_wp, &
            &7.51479827404052614e-01_wp,5.51984407763516316e-01_wp, &
            &2.92988817607606256e-01_wp,-2.39929153518002453e-01_wp, &
            &1.51126863261943756e+00_wp,1.22058450180107414e+00_wp], &
        .true.)
    call check_scipy('quintic, 1st and 2nd derivatives', 6_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [1_ip,2_ip], &
        [2.50000000000000000e+00_wp,0.00000000000000000e+00_wp], &
        [1_ip,2_ip], &
        [-1.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &2.11734318841675151e-01_wp,4.34288273640697220e-01_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &1.84194622333176050e+00_wp,2.12794760754490930e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [3.09000077209058277e-17_wp,1.05867159420837603e-01_wp, &
            &3.23011296241186185e-01_wp,5.43762945333751690e-01_wp, &
            &7.73256421149732143e-01_wp,1.29635025775721591e+00_wp, &
            &1.53687152630726831e+00_wp,1.48394947327238746e+00_wp, &
            &1.14533153538210275e+00_wp,7.40038264534454981e-01_wp, &
            &4.98927092768304381e-01_wp,1.74940827846021218e-01_wp, &
            &-2.82640132543585165e-01_wp,1.77808827060601926e+00_wp, &
            &1.39499498029209246e+00_wp,1.22058450180107414e+00_wp], &
        .true.)
    call check_scipy('natural quintic', 6_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [3_ip,4_ip], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp], &
        [3_ip,4_ip], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &2.11734318841675151e-01_wp,4.34288273640697220e-01_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &1.84194622333176050e+00_wp,2.12794760754490930e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [6.00519430217741656e-17_wp,1.08270125665623440e-01_wp, &
            &3.25500688970243313e-01_wp,5.41543208573645907e-01_wp, &
            &7.73449823526620395e-01_wp,1.29601394120709656e+00_wp, &
            &1.53786962532367855e+00_wp,1.48001047737871727e+00_wp, &
            &1.14755045947241174e+00_wp,7.38867338856236011e-01_wp, &
            &5.12403512287596175e-01_wp,1.07597478671105320e-01_wp, &
            &3.21537997205946086e-02_wp,2.42553946010311328e-01_wp, &
            &7.15066048585533243e-01_wp,1.22058450180107414e+00_wp], &
        .true.)
    call check_scipy('quintic, 2nd and 4th / 1st and 3rd derivatives', 6_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [2_ip,4_ip], &
        [5.00000000000000000e-01_wp,-2.00000000000000000e+00_wp], &
        [1_ip,3_ip], &
        [-1.00000000000000000e+00_wp,1.50000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &2.11734318841675151e-01_wp,4.34288273640697220e-01_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &1.84194622333176050e+00_wp,2.12794760754490930e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [1.60283196408479917e-16_wp,1.04714467633531108e-01_wp, &
            &3.21793161557172358e-01_wp,5.44840193736601752e-01_wp, &
            &7.73171981093186189e-01_wp,1.29648955054451687e+00_wp, &
            &1.53651900281223064e+00_wp,1.48216369346056820e+00_wp, &
            &1.14635034253927914e+00_wp,7.39497533642207716e-01_wp, &
            &5.05191638279399946e-01_wp,1.43631572011400921e-01_wp, &
            &-1.36276095049119694e-01_wp,1.03924163563965832e+00_wp, &
            &1.39499498029209246e+00_wp,1.22058450180107414e+00_wp], &
        .true.)
    call check_scipy('degree 7, 1st to 3rd derivatives', 8_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [1_ip,2_ip,3_ip], &
        [2.50000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &-8.00000000000000000e+00_wp], &
        [1_ip,2_ip,3_ip], &
        [-1.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &7.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &2.11734318841675151e-01_wp,4.34288273640697220e-01_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &1.84194622333176050e+00_wp,2.12794760754490930e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [-3.68675793350666654e-17_wp,7.56193995863125717e-02_wp, &
            &2.30722354457990220e-01_wp,3.90782176430710670e-01_wp, &
            &5.65986970061710393e-01_wp,1.00857832635399869e+00_wp, &
            &1.36339520983240847e+00_wp,1.50924778852803199e+00_wp, &
            &1.49058562492802804e+00_wp,1.20764496421472023e+00_wp, &
            &8.81286361949213837e-01_wp,2.81885427887810680e-01_wp, &
            &2.77394628823517397e-01_wp,-7.63914808901153708e-01_wp, &
            &1.87977423376718500e+00_wp,1.58273420928549191e+00_wp, &
            &1.34516341500894421e+00_wp,1.22058450180107414e+00_wp], &
        .true.)
    call check_scipy('quintic, 2 conditions at the left end, none at the right', 6_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [1_ip,2_ip], &
        [2.50000000000000000e+00_wp,0.00000000000000000e+00_wp], &
        [integer(ip)::], &
        [real(wp)::], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &2.11734318841675151e-01_wp,4.34288273640697220e-01_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [3.09000077209058277e-17_wp,1.05867159420837603e-01_wp, &
            &3.23011296241186185e-01_wp,5.43758068132031092e-01_wp, &
            &7.73266409284855016e-01_wp,1.29632522914052473e+00_wp, &
            &1.53700759952292287e+00_wp,1.48018668490381766e+00_wp, &
            &1.14746423251717755e+00_wp,3.83326599111285860e-01_wp, &
            &-9.07751451442876667e-02_wp,-1.30402073743803928e-02_wp, &
            &6.84886011902582026e-01_wp,1.22058450180107414e+00_wp], &
        .false.)
    call check_scipy('quintic, none at the left end, 1 at the right', 6_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [integer(ip)::], &
        [real(wp)::], &
        [1_ip], &
        [-1.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &4.52606849669264233e-01_wp,5.11376374075591444e-01_wp, &
            &1.37860028897311127e+00_wp,1.46477597765045697e+00_wp, &
            &1.49018849755471106e+00_wp,1.83148010778514170e+00_wp, &
            &1.84194622333176050e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,2.25569470562282048e-01_wp, &
            &4.82550884550556503e-01_wp,1.12743495943254524e+00_wp, &
            &1.56007937618562931e+00_wp,1.48058714181358253e+00_wp, &
            &1.14723853961139621e+00_wp,7.39028810390416790e-01_wp, &
            &2.44737055561496858e-01_wp,-5.17290276916546193e-02_wp, &
            &4.64520029728331327e-02_wp,1.45219525713472208e+00_wp, &
            &1.22058450180107414e+00_wp], &
        .false.)
    call check_scipy('quartic (odd order), 1st and 2nd derivatives', 5_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [1_ip,2_ip], &
        [2.50000000000000000e+00_wp,0.00000000000000000e+00_wp], &
        [1_ip,2_ip], &
        [-1.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,1.05867159420837575e-01_wp, &
            &3.23011296241186185e-01_wp,4.43447561654980726e-01_wp, &
            &4.81991611872427839e-01_wp,9.44988331524351355e-01_wp, &
            &1.42168813331178412e+00_wp,1.47748223760258401e+00_wp, &
            &1.66083430266992638e+00_wp,1.83671316555845099e+00_wp, &
            &1.98494691543833479e+00_wp,2.56397380377245465e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp], &
        [-1.59530301101284326e-17_wp,6.61669746380234708e-02_wp, &
            &2.68049034788764851e-01_wp,5.40166775317156511e-01_wp, &
            &8.05620304630848438e-01_wp,1.19415638068476992e+00_wp, &
            &1.52090037189253136e+00_wp,1.45824658403930818e+00_wp, &
            &1.07876709643756064e+00_wp,7.42983937318878462e-01_wp, &
            &5.22445255875947479e-01_wp,2.04827315034548735e-01_wp, &
            &-1.90811418165743485e-01_wp,1.69400175585599144e+00_wp, &
            &1.32959105085796048e+00_wp,1.22058450180107414e+00_wp], &
        .false.)
    call check_scipy('cubic, no conditions (not-a-knot)', 4_ip, &
        [0.00000000000000000e+00_wp,2.11734318841675151e-01_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &2.12794760754490930e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,5.16792327864322387e-01_wp, &
            &9.80554419705869096e-01_wp,1.01286056082915299e+00_wp, &
            &1.10923367334798106e+00_wp,1.06429578852996576e+00_wp, &
            &9.42843319239983546e-01_wp,9.05612468592850495e-01_wp, &
            &4.17673584541643272e-01_wp,4.04865928911327555e-01_wp, &
            &1.66370231062872409e-01_wp,1.22058450180107414e+00_wp], &
        [integer(ip)::], &
        [real(wp)::], &
        [integer(ip)::], &
        [real(wp)::], &
        [0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &0.00000000000000000e+00_wp,0.00000000000000000e+00_wp, &
            &4.34288273640697220e-01_wp,4.52606849669264233e-01_wp, &
            &5.11376374075591444e-01_wp,1.37860028897311127e+00_wp, &
            &1.46477597765045697e+00_wp,1.49018849755471106e+00_wp, &
            &1.83148010778514170e+00_wp,1.84194622333176050e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp, &
            &3.00000000000000000e+00_wp,3.00000000000000000e+00_wp], &
        [0.00000000000000000e+00_wp,3.63420107070823895e-01_wp, &
            &7.36342717912815137e-01_wp,1.03678223769078404e+00_wp, &
            &1.55767507205356881e+00_wp,1.44053532229249015e+00_wp, &
            &9.72567970627155609e-01_wp,7.51461125074345149e-01_wp, &
            &5.52658986443271161e-01_wp,-6.35524063800350231e-02_wp, &
            &1.10383235906312410e-02_wp,1.22058450180107414e+00_wp], &
        .false.)

    end subroutine test_scipy
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compare with one SciPy case (`kntopt = 1`). If `default_knots`, SciPy chose
!  its own knots, so the knots are compared too.

    subroutine check_scipy(name, k, x, y, ibcl, fbcl, ibcr, fbcr, t, c, default_knots)

    character(len=*),intent(in)         :: name
    integer(ip),intent(in)              :: k           !! order (SciPy's `k` is the degree, `k-1`)
    real(wp),dimension(:),intent(in)    :: x, y        !! data
    integer(ip),dimension(:),intent(in) :: ibcl, ibcr  !! derivative orders
    real(wp),dimension(:),intent(in)    :: fbcl, fbcr  !! derivative values
    real(wp),dimension(:),intent(in)    :: t, c        !! SciPy's knots and coefficients
    logical,intent(in)                  :: default_knots  !! if SciPy chose the knots

    real(wp),dimension(:),allocatable :: tx, bc  !! knots and coefficients
    integer(ip) :: iflag  !! status flag
    logical :: ok

    call fit(x,y,k,ibcl,ibcr,fbcl,fbcr,1_ip,tx,bc,iflag)
    ok = iflag==0 .and. size(tx)==size(t) .and. size(bc)==size(c)
    if (ok) then
        ok = maxval(abs(tx-t)) <= kind_tol(1.0e-15_wp)*maxval(abs(t)) .and. &
             maxval(abs(bc-c)) <= kind_tol(1.0e-11_wp)*maxval(abs(c))
        write(*,'(A,ES10.2,A)') 'SciPy: '//name//': max coefficient difference ', &
                                maxval(abs(bc-c))/maxval(abs(c)), &
                                trim(merge(' (SciPy knots)', '              ', default_knots))
    end if
    call check('SciPy: '//name, ok)

    end subroutine check_scipy
!*****************************************************************************************

!*****************************************************************************************
!>
!  Multiple outputs: the same as separate single-output fits (bit for bit,
!  since the same factorization is used), and evaluation with [[db1val]].

    subroutine test_multi()

    integer(ip),parameter :: nd = 11  !! number of data points
    integer(ip),parameter :: nf = 3   !! number of outputs
    real(wp),dimension(:),allocatable :: x, tx, txm, tx1, bc1, tleft, tright
    real(wp),dimension(:,:),allocatable :: f, fbcl, fbcr, bcm
    real(wp),dimension(nf) :: fm
    integer(ip),dimension(:),allocatable :: ibcl, ibcr
    integer(ip) :: k, nl, nr, kntopt, j, n, iflag, iflag1, inbvx, i
    real(wp) :: xv
    logical :: same, same_val

    same = .true.
    same_val = .true.
    do k = 3, 8
        do nl = 0, (k-1)/2
            nr = (k-1)/2 - nl
            do kntopt = 1, 3
                ibcl = orders(nl, k, 3_ip)
                ibcr = orders(nr, k, 3_ip)
                n = nd + nl + nr
                x = grid(nd, 0.0_wp, 2.0_wp)
                if (allocated(f)) deallocate(f, fbcl, fbcr, bcm, txm)
                allocate(f(nd,nf), fbcl(nl,nf), fbcr(nr,nf), bcm(n,nf), txm(n+k))
                call random_number(f)
                call random_number(fbcl)
                call random_number(fbcr)
                if (kntopt == 3) then
                    call end_knots(x, k, tleft, tright)
                    call db1ink(x,nd,f,k,ibcl,ibcr,fbcl,fbcr,tleft,tright,txm,bcm,iflag)
                else
                    call db1ink(x,nd,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,txm,bcm,iflag)
                end if
                if (iflag /= 0) then
                    same = .false.
                    cycle
                end if
                do j = 1, nf
                    call fit(x,f(:,j),k,ibcl,ibcr,fbcl(:,j),fbcr(:,j),kntopt,tx1,bc1,iflag1)
                    if (iflag1 /= 0) then
                        same = .false.
                    else if (.not. (same_values(tx1,txm) .and. same_values(bcm(:,j),bc1))) then
                        same = .false.
                    end if
                end do
                ! evaluate all outputs at once
                inbvx = 1
                do i = 0, 20
                    xv = x(1) + (x(nd)-x(1))*real(i,wp)/20.0_wp
                    call db1val(xv,1_ip,txm,n,k,bcm,fm,iflag,inbvx)
                    if (iflag /= 0) then
                        same_val = .false.
                        cycle
                    end if
                    do j = 1, nf
                        if (abs(fm(j)-val(xv,1_ip,txm,bcm(:,j),k)) > &
                            kind_tol(1.0e-12_wp)*max(1.0_wp,abs(fm(j)))) same_val = .false.
                    end do
                end do
            end do
        end do
    end do
    call check('multiple outputs: same as separate fits', same)
    call check('multiple outputs: evaluation', same_val)

    end subroutine test_multi
!*****************************************************************************************

!*****************************************************************************************
!>
!  Object-oriented interface: [[bspline_1d]] `initialize` methods and
!  constructors give the same splines as the subroutine interface.

    subroutine test_oo()

    integer(ip),parameter :: nd = 10  !! number of data points
    integer(ip),parameter :: k = 6    !! quintic
    integer(ip),parameter :: nf = 2   !! number of outputs
    type(bspline_1d) :: s, s2
    real(wp),dimension(:),allocatable :: x, f, tx, bc, tx_oo, bc_oo, tleft, tright
    real(wp),dimension(:,:),allocatable :: fm, fbclm, fbcrm, bcm, bcm_oo
    real(wp),dimension(nf) :: vm
    real(wp) :: v, v1, xv
    integer(ip) :: iflag, iflag2, j, kntopt
    logical :: ok
    integer(ip),dimension(2),parameter :: ibcl = [2_ip, 1_ip]  !! orders at the left end
    integer(ip),dimension(1),parameter :: ibcr = [3_ip]        !! order at the right end
    real(wp),dimension(2),parameter :: fbcl = [0.25_wp, -1.0_wp]
    real(wp),dimension(1),parameter :: fbcr = [2.0_wp]

    x = grid(nd, 0.0_wp, 3.0_wp)
    f = cos(x)

    do kntopt = 1, 3
        call fit(x,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,tx,bc,iflag)
        if (kntopt == 3) then
            call end_knots(x, k, tleft, tright)
            call s%initialize(x,f,k,ibcl,ibcr,fbcl,fbcr,tleft,tright,iflag2)
            s2 = bspline_1d(x,f,k,ibcl,ibcr,fbcl,fbcr,tleft,tright)
        else
            call s%initialize(x,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,iflag2)
            s2 = bspline_1d(x,f,k,ibcl,ibcr,fbcl,fbcr,kntopt)
        end if
        ok = iflag==0 .and. iflag2==0 .and. s%status_ok() .and. s2%status_ok()
        call check('OO initialize and constructor', ok)
        if (.not. ok) cycle
        call s%get_knots(tx_oo, iflag2)
        call s%get_coefficients(bc_oo, iflag2)
        call check('OO initialize: same knots and coefficients', &
                   same_values(tx_oo,tx) .and. same_values(bc_oo,bc))
        call s2%get_knots(tx_oo, iflag2)
        call s2%get_coefficients(bc_oo, iflag2)
        call check('OO constructor: same knots and coefficients', &
                   same_values(tx_oo,tx) .and. same_values(bc_oo,bc))
        xv = x(1) + 0.3_wp*(x(2)-x(1))
        call s%evaluate(xv,1_ip,v,iflag2)
        v1 = val(xv,1_ip,tx,bc,k)
        call check('OO evaluate', iflag2==0 .and. v==v1)
        call s%evaluate(x(1),2_ip,v,iflag2)
        call check('OO evaluate: left boundary condition', &
                   iflag2==0 .and. abs(v-fbcl(1)) < kind_tol(1.0e-10_wp))
    end do

    ! extrapolation flag
    s = bspline_1d(x,f,k,ibcl,ibcr,fbcl,fbcr,1_ip,extrap=.true.)
    call s%evaluate(x(nd)+0.1_wp,0_ip,v,iflag)
    call check('OO constructor: extrapolation', iflag==0)

    ! multiple outputs
    allocate(fm(nd,nf), fbclm(size(ibcl),nf), fbcrm(size(ibcr),nf))
    fm(:,1) = cos(x)
    fm(:,2) = x**2
    fbclm(:,1) = fbcl
    fbclm(:,2) = [2.0_wp, 0.0_wp]
    fbcrm(:,1) = fbcr
    fbcrm(:,2) = [0.0_wp]
    do kntopt = 1, 3
        if (kntopt == 3) then
            call s%initialize(x,fm,k,ibcl,ibcr,fbclm,fbcrm,tleft,tright,iflag)
        else
            call s%initialize(x,fm,k,ibcl,ibcr,fbclm,fbcrm,kntopt,iflag)
        end if
        ok = iflag==0 .and. s%number_of_outputs()==nf
        call check('OO multiple outputs: initialize', ok)
        if (.not. ok) cycle
        call s%get_coefficients(bcm_oo, iflag)
        do j = 1, nf
            call fit(x,fm(:,j),k,ibcl,ibcr,fbclm(:,j),fbcrm(:,j),kntopt,tx,bc,iflag2)
            ok = .false.
            if (iflag2 == 0) then
                if (size(bcm_oo,2) == nf) ok = same_values(bcm_oo(:,j), bc)
            end if
            call check('OO multiple outputs: same coefficients', ok)
        end do
        call s%evaluate(x(nd),1_ip,vm,iflag)
        ! the second output is x**2, which is reproduced
        call check('OO multiple outputs: evaluate', &
                   iflag==0 .and. abs(vm(2)-2.0_wp*x(nd)) < kind_tol(1.0e-10_wp))
    end do

    ! errors
    call s%initialize(x,f,k,[1_ip,1_ip],ibcr,fbcl,fbcr,1_ip,iflag)
    call check('OO: error 2003', iflag==2003 .and. .not. s%status_ok())
    call s%evaluate(x(1),0_ip,v,iflag)
    call check('OO: not initialized after an error', iflag/=0 .and. v==0.0_wp)
    s = bspline_1d(x,f,k,ibcl,ibcr,fbcl,[real(wp)::],1_ip)
    call check('OO constructor: error 2009', .not. s%status_ok())
    call s%initialize(x,fm,k,ibcl,ibcr,fbclm(:,1:1),fbcrm,1_ip,iflag)
    call check('OO multiple outputs: error 2009', iflag==2009)

    end subroutine test_oo
!*****************************************************************************************

!*****************************************************************************************
!>
!  Invalid inputs.

    subroutine test_errors()

    integer(ip),parameter :: nd = 8  !! number of data points
    integer(ip),parameter :: k = 6   !! quintic
    real(wp),dimension(:),allocatable :: x, f, tx, bc, tleft, tright
    real(wp),dimension(:,:),allocatable :: fm, bcm
    integer(ip) :: iflag, n
    integer(ip),dimension(0) :: inone
    real(wp),dimension(0) :: rnone

    x = grid(nd, 0.0_wp, 1.0_wp)
    f = x**2
    n = nd + 3

    ! valid case (2 conditions at the left end, 1 at the right)
    call fit(x,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: valid case', iflag==0)

    ! derivative orders
    call fit(x,f,k,[0_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2003 (ibcl < 1)', iflag==2003)
    call fit(x,f,k,[1_ip,6_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2003 (ibcl > k-1)', iflag==2003)
    call fit(x,f,k,[2_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2003 (ibcl repeated)', iflag==2003)
    call fit(x,f,k,[1_ip,2_ip],[0_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2004 (ibcr < 1)', iflag==2004)
    call fit(x,f,k,[1_ip],[3_ip,3_ip],[0.0_wp],[0.0_wp,0.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2004 (ibcr repeated)', iflag==2004)

    ! too many conditions at one end
    call fit(x,f,k,[1_ip,2_ip,3_ip],[1_ip],[0.0_wp,2.0_wp,0.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2010 (left)', iflag==2010)
    call fit(x,f,k,inone,[1_ip,2_ip,3_ip],rnone,[2.0_wp,2.0_wp,0.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2010 (right)', iflag==2010)
    call fit(x,f,4_ip,[1_ip,2_ip],inone,[0.0_wp,2.0_wp],rnone,1_ip,tx,bc,iflag)
    call check('errors: 2010 (cubic)', iflag==2010)

    ! singular system: a single cubic piece (n = k) with its 3rd derivative
    ! (which is constant) specified at both ends
    deallocate(tx, bc)
    allocate(tx(2+2+4), bc(2+2))
    call db1ink(x(1:2),2_ip,f(1:2),4_ip,[3_ip],[3_ip],[1.0_wp],[1.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2007 (singular system)', iflag==2007)

    ! derivative values do not match the orders
    call fit(x,f,k,[1_ip,2_ip],[1_ip],[0.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 2009 (fbcl)', iflag==2009)
    call fit(x,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],rnone,1_ip,tx,bc,iflag)
    call check('errors: 2009 (fbcr)', iflag==2009)

    ! knot option
    call fit(x,f,k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],4_ip,tx,bc,iflag)
    call check('errors: 2005 (kntopt=4)', iflag==2005)
    call fit(x,f,k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],0_ip,tx,bc,iflag)
    call check('errors: 2005 (kntopt=0)', iflag==2005)
    call end_knots(x, k, tleft, tright)
    deallocate(tx, bc)
    allocate(tx(nd+2+k), bc(nd+2))
    call db1ink(x,nd,f,k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],tleft(2:),tright,tx,bc,iflag)
    call check('errors: 2008 (size of tleft)', iflag==2008)
    call db1ink(x,nd,f,k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],tleft,tright(k-1:1:-1),tx,bc,iflag)
    call check('errors: 2006 (tright not increasing)', iflag==2006)

    ! array sizes (n = nx+nl+nr coefficients, n+k knots)
    deallocate(tx, bc)
    allocate(tx(nd+2+k), bc(nd+2))
    call db1ink(x,nd,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 712 (size of tx is n+k for one condition at each end)', iflag==712)
    deallocate(tx)
    allocate(tx(n+k))
    call db1ink(x,nd,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 800 (size of bcoef)', iflag==800)
    deallocate(bc)
    allocate(bc(n))
    call db1ink(x,nd,f(2:),k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 700 (size of fcn)', iflag==700)
    call db1ink(x,nd-1,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 706 (size of x)', iflag==706)
    call db1ink(x,nd,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: sizes are right', iflag==0)

    ! data
    call db1ink(x(nd:1:-1),nd,f,k,[1_ip,2_ip],[1_ip],[0.0_wp,2.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 5 (x not increasing)', iflag==5)
    deallocate(tx, bc)
    allocate(tx(1+2+k), bc(1+2))
    call db1ink(x(1:1),1_ip,f(1:1),k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 3 (nx < 2)', iflag==3)
    deallocate(tx, bc)
    allocate(tx(3+2+k), bc(3+2))
    call db1ink(x(1:3),3_ip,f(1:3),k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: 4 (nx+nl+nr < k)', iflag==4)
    deallocate(tx, bc)
    allocate(tx(4+2+k), bc(4+2))
    call db1ink(x(1:4),4_ip,f(1:4),k,[1_ip],[1_ip],[0.0_wp],[2.0_wp],1_ip,tx,bc,iflag)
    call check('errors: nx+nl+nr = k is allowed', iflag==0)
    call db1ink(x(1:4),4_ip,f(1:4),2_ip,inone,inone,rnone,rnone,1_ip,tx(1:6),bc(1:4),iflag)
    call check('errors: 806 (k < 3)', iflag==806)

    ! multiple outputs
    deallocate(tx)
    allocate(tx(n+k), fm(nd,2), bcm(n,3))
    fm(:,1) = f
    fm(:,2) = x
    call db1ink(x,nd,fm,k,[1_ip,2_ip],[1_ip],reshape([0.0_wp,2.0_wp,1.0_wp,0.0_wp],[2,2]),&
                reshape([2.0_wp,1.0_wp],[1,2]),1_ip,tx,bcm,iflag)
    call check('errors: 6001 (number of outputs)', iflag==6001)
    deallocate(bcm)
    allocate(bcm(n,2))
    call db1ink(x,nd,fm,k,[1_ip,2_ip],[1_ip],reshape([0.0_wp,2.0_wp,1.0_wp,0.0_wp],[2,2]),&
                reshape([2.0_wp,1.0_wp],[1,2]),1_ip,tx,bcm,iflag)
    call check('errors: multiple outputs valid case', iflag==0)
    call db1ink(x,nd,fm,k,[1_ip,2_ip],[1_ip],reshape([0.0_wp,2.0_wp],[2,1]),&
                reshape([2.0_wp,1.0_wp],[1,2]),1_ip,tx,bcm,iflag)
    call check('errors: 2009 (fbcl outputs)', iflag==2009)
    call db1ink(x,nd,fm,k,[1_ip,2_ip],[1_ip],reshape([0.0_wp,2.0_wp,1.0_wp,0.0_wp],[2,2]),&
                reshape([2.0_wp,1.0_wp],[2,1]),1_ip,tx,bcm,iflag)
    call check('errors: 2009 (fbcr shape)', iflag==2009)
    call db1ink(x,nd,fm,k,[1_ip,2_ip],[1_ip],reshape([0.0_wp,2.0_wp,1.0_wp,0.0_wp],[2,2]),&
                reshape([2.0_wp,1.0_wp],[1,2]),5_ip,tx,bcm,iflag)
    call check('errors: 2005 (multiple outputs)', iflag==2005)

    ! the messages
    call check('errors: message 2009', index(get_status_message(2009_ip),'fbcl')>0)
    call check('errors: message 2010', index(get_status_message(2010_ip),'(k-1)/2')>0)

    end subroutine test_errors
!*****************************************************************************************

!*****************************************************************************************
!>
!  Two adjacent points at an end: for odd `k` with the maximum number of
!  conditions, the first interior knot is halfway between them, which rounds to
!  the end point. The end interval is then empty, so an error must be returned
!  (not a spline with `NaN` coefficients).

    subroutine test_close_points()

    integer(ip),parameter :: nd = 10  !! number of data points
    real(wp),dimension(:),allocatable :: x, f, tx, bc, fbcl, fbcr
    integer(ip),dimension(:),allocatable :: ibcl, ibcr
    integer(ip) :: k, m, i, iside, iother, kntopt, iflag
    logical :: ok

    ok = .true.
    do k = 3, 9, 2
        m = (k-1)/2  ! maximum number of conditions
        do iside = 1, 2       ! end with the close points
            do iother = 0, 1  ! no conditions, or the maximum, at the other end
                x = [(1.0_wp + real(i-1,wp)/real(nd-1,wp), i = 1, nd)]
                x(nd) = 2.0_wp
                if (iside == 1) then
                    x(2) = nearest(1.0_wp, 1.0_wp)
                    ibcl = [(i, i = 1, m)]
                    ibcr = [(i, i = 1, m*iother)]
                else
                    x(nd-1) = nearest(2.0_wp, -1.0_wp)
                    ibcl = [(i, i = 1, m*iother)]
                    ibcr = [(i, i = 1, m)]
                end if
                f = x**2
                fbcl = [(0.0_wp, i = 1, size(ibcl))]
                fbcr = [(0.0_wp, i = 1, size(ibcr))]
                do kntopt = 1, 3
                    call fit(x,f,k,ibcl,ibcr,fbcl,fbcr,kntopt,tx,bc,iflag)
                    if (iflag /= 2007) then
                        write(*,'(A,*(1X,I0))') 'close points: k, iside, iother, kntopt, iflag = ', &
                                                 k, iside, iother, kntopt, iflag
                        ok = .false.
                    end if
                end do
            end do
        end do
    end do
    call check('errors: 2007 (two points at an end are too close together)', ok)

    end subroutine test_close_points
!*****************************************************************************************

!*****************************************************************************************
!>
!  An invalid spline order gives an error from the `initialize` methods (even if
!  it is so large that arrays with that size can't be allocated).

    subroutine test_invalid_order()

    integer(ip),parameter :: nd = 8  !! number of data points
    integer(ip),dimension(3),parameter :: bad = [huge(1_ip), nd+4_ip, -5_ip]  !! invalid orders
    type(bspline_1d) :: s1
    type(bspline_2d) :: s2
    real(wp),dimension(nd) :: x
    real(wp),dimension(nd,2) :: fm
    real(wp),dimension(nd,nd) :: f2
    real(wp),dimension(nd,nd,2) :: f2m
    real(wp),dimension(1) :: d1
    real(wp),dimension(1,2) :: d2
    integer(ip) :: i, iflag

    x = grid(nd, 0.0_wp, 1.0_wp)
    fm = 1.0_wp; f2 = 1.0_wp; f2m = 1.0_wp
    d1 = 0.0_wp; d2 = 0.0_wp
    do i = 1, size(bad,kind=ip)
        call s1%initialize(x,x,bad(i),iflag)
        call check('invalid order: 1D', iflag==4)
        call s1%initialize(x,fm,bad(i),iflag)
        call check('invalid order: 1D multiple outputs', iflag==4)
        call s1%initialize(x,x,bad(i),x,iflag)
        call check('invalid order: 1D with knots', iflag==501)
        call s1%initialize(x,x,bad(i),[1_ip],[1_ip],d1,d1,1_ip,iflag)
        call check('invalid order: 1D with boundary conditions', iflag==4)
        call s1%initialize(x,fm,bad(i),[1_ip],[1_ip],d2,d2,1_ip,iflag)
        call check('invalid order: 1D with boundary conditions, multiple outputs', iflag==4)
        call s1%initialize(x,x,bad(i),[1_ip],[1_ip],d1,d1,d1,d1,iflag)
        call check('invalid order: 1D with boundary conditions and end knots', iflag==4)
        call s2%initialize(x,x,f2,4_ip,bad(i),iflag)
        call check('invalid order: 2D', iflag==8)
        call s2%initialize(x,x,f2m,4_ip,bad(i),iflag)
        call check('invalid order: 2D multiple outputs', iflag==8)
    end do

    end subroutine test_invalid_order
!*****************************************************************************************

!*****************************************************************************************
    end program bspline_bcs_test
!*****************************************************************************************
