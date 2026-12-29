![bspline-fortran](media/bspline-fortran.png)
============

Multidimensional B-Spline Interpolation of Data on a Regular Grid.

## Status
[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
[![GitHub release](https://img.shields.io/github/release/jacobwilliams/bspline-fortran.svg)](https://github.com/jacobwilliams/bspline-fortran/releases/latest)
[![Build Status](https://github.com/jacobwilliams/bspline-fortran/actions/workflows/CI.yml/badge.svg)](https://github.com/jacobwilliams/bspline-fortran/actions)
[![codecov](https://codecov.io/gh/jacobwilliams/bspline-fortran/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/bspline-fortran)
[![last-commit](https://img.shields.io/github/last-commit/jacobwilliams/bspline-fortran)](https://github.com/jacobwilliams/bspline-fortran/commits/master)
[![DOI](https://zenodo.org/badge/31299552.svg)](https://zenodo.org/badge/latestdoi/31299552)

## Brief description

The library provides subroutines for 1D-6D interpolation and extrapolation using B-splines. The code is written in modern Fortran (i.e., Fortran 2003+). There are two ways to use the module, via a basic subroutine interface and an object-oriented interface. Both are thread safe.

## Subroutine interface

The core routines for the subroutine interface are:

```fortran
!f(x)
subroutine db1ink(x,nx,fcn,kx,iknot,tx,bcoef,iflag)
subroutine db1val(xval,idx,tx,nx,kx,bcoef,f,iflag,inbvx,w0,extrap)

!f(x,y)
subroutine db2ink(x,nx,y,ny,fcn,kx,ky,iknot,tx,ty,bcoef,iflag)
subroutine db2val(xval,yval,idx,idy,tx,ty,nx,ny,kx,ky,bcoef,f,iflag,inbvx,inbvy,iloy,w1,w0,extrap)

!f(x,y,z)
subroutine db3ink(x,nx,y,ny,z,nz,fcn,kx,ky,kz,iknot,tx,ty,tz,bcoef,iflag)
subroutine db3val(xval,yval,zval,idx,idy,idz,tx,ty,tz,nx,ny,nz,kx,ky,kz,bcoef,f,iflag,inbvx,inbvy,inbvz,iloy,iloz,w2,w1,w0,extrap)

!f(x,y,z,q)
subroutine db4ink(x,nx,y,ny,z,nz,q,nq,fcn,kx,ky,kz,kq,iknot,tx,ty,tz,tq,bcoef,iflag)
subroutine db4val(xval,yval,zval,qval,idx,idy,idz,idq,tx,ty,tz,tq,nx,ny,nz,nq,kx,ky,kz,kq,bcoef,f,iflag,inbvx,inbvy,inbvz,inbvq,iloy,iloz,iloq,w3,w2,w1,w0,extrap)

!f(x,y,z,q,r)
subroutine db5ink(x,nx,y,ny,z,nz,q,nq,r,nr,fcn,kx,ky,kz,kq,kr,iknot,tx,ty,tz,tq,tr,bcoef,iflag)
subroutine db5val(xval,yval,zval,qval,rval,idx,idy,idz,idq,idr,tx,ty,tz,tq,tr,nx,ny,nz,nq,nr,kx,ky,kz,kq,kr,bcoef,f,iflag,inbvx,inbvy,inbvz,inbvq,inbvr,iloy,iloz,iloq,ilor,w4,w3,w2,w1,w0,extrap)

!f(x,y,z,q,r,s)
subroutine db6ink(x,nx,y,ny,z,nz,q,nq,r,nr,s,ns,fcn,kx,ky,kz,kq,kr,ks,iknot,tx,ty,tz,tq,tr,ts,bcoef,iflag)
subroutine db6val(xval,yval,zval,qval,rval,sval,idx,idy,idz,idq,idr,ids,tx,ty,tz,tq,tr,ts,nx,ny,nz,nq,nr,ns,kx,ky,kz,kq,kr,ks,bcoef,f,iflag,inbvx,inbvy,inbvz,inbvq,inbvr,inbvs,iloy,iloz,iloq,ilor,ilos,w5,w4,w3,w2,w1,w0,extrap)
```

The ```ink``` routines compute the interpolant coefficients, and the ```val``` routines evalute the interpolant at the specified value of each coordinate. The 2D and 3D routines are extensively refactored versions of the original routines from the [NIST Core Math Library](http://www.nist.gov/itl/math/mcsd-software.cfm).  The others are new, and are simply extensions of the same algorithm into the other dimensions.

## Object-oriented interface

In addition to the main subroutines, an object-oriented interface is also provided. For example, for the 3D case:

```Fortran
type(bspline_3d) :: s
call s%initialize(x,y,z,fcn,kx,ky,kz,iflag,extrap)
call s%evaluate(xval,yval,zval,idx,idy,idz,f,iflag)
call s%destroy()
```
Which uses the default "not-a-knot" end conditions. You can also specify the knot vectors (in this case, `tx`, `ty`, and `tz`) manually during class initialization:

```Fortran
call s%initialize(x,y,z,fcn,kx,ky,kz,tx,ty,tz,iflag,extrap)
```

The various bspline classes can also be initialized using constructors, which have similar interfaces as the `initialize` methods. For example:

```Fortran
type(bspline_3d) :: s
s = bspline_3d(x,y,z,fcn,kx,ky,kz,iflag,extrap)
```

## Spline order

The various `k` inputs (i.e., `kx`, `ky`, etc.) specify the spline order for each dimension. The order is the polynomial degree + 1. For example:

* `k=2` : Linear
* `k=3` : Quadratic
* `k=4` : Cubic
* etc.

## Extrapolation

The library optionally supports extrapolation for points outside the range of the coefficients. This is disabled by default (in which case an error code is returned for points outside the bounds). To enable extrapolation, use the optional `extrap` input to the various `db*val` subroutines or the `initialize` methods from the object-oriented interface.

## Integration

The library also contains routines for computing definite integrals of bsplines. There are two methods (currently only for 1D):

* Basic version: `db1sqad` (`integral` in the object-oriented interface) -- Computes the integral on `(x1,x2)` of a b-spline by applying a 2, 6, or 10 point Gauss formula on subintervals of `(x1,x2)`. This is only valid for orders <= 20.
* More general version: `db1fqad` (`fintegral` in the object-oriented interface) -- Computes the integral on `(x1,x2)` of a product of a user-defined function `fun(x)` and the ith derivative of a b-spline with an adaptive 8-point Legendre-Gauss algorithm.

Note that extrapolation is not currently supported for these.

## Roots and extrema

There are also routines for finding roots and extrema of 1D b-splines (orders >= 2):

* `db1root` (`roots` in the object-oriented interface) -- Finds all the roots of `s(x) = a` on the spline domain. Knot intervals are screened with the convex hull property of the b-spline coefficients, and the roots in each polynomial piece are isolated by Bernstein subdivision (closed form for linear and quadratic pieces). Roots of even multiplicity (where the spline touches `a`) are also found.
* `db1min` and `db1max` (`minimum` and `maximum` in the object-oriented interface) -- Find the global minimum or maximum on an interval, from the roots of the derivative (computed in closed form for cubic splines), the interior knots, and the end points.
* `inverse` (object-oriented interface only) -- Finds the unique `x` with `s(x) = y`, for example for a monotonic spline.

## Knots, coefficients, and control points

The subroutine interface returns the knots and b-spline coefficients from the `db*ink` routines. In the object-oriented interface, they can be retrieved with the `get_knots` and `get_coefficients` methods, and a class can be initialized directly from them (without interpolating any data) with `initialize_from_coefficients`. This can be used to save a spline and load it later. For example, in 2D:

```Fortran
type(bspline_2d) :: s1, s2
real(wp),dimension(:),allocatable :: tx, ty
real(wp),dimension(:,:),allocatable :: bcoef
call s1%initialize(x,y,fcn,kx,ky,iflag)
call s1%get_knots(tx,ty,iflag)
call s1%get_coefficients(bcoef,iflag)
! ... save tx, ty, bcoef, kx, ky, and then later:
call s2%initialize_from_coefficients(tx,ty,bcoef,kx,ky,iflag)
```

The coefficients are the values of the control points of the spline. Their locations are the Greville abscissae (the average of the `k-1` interior knots of each basis function), which are computed by the `greville_abscissae` subroutine. For a 1D spline, the `control_points` method returns both. The spline lies within the convex hull of its control points. In more than one dimension, the control net is the tensor product of the Greville abscissae in each direction, with the coefficient array.

## Multiple outputs

Several functions of the same inputs (on the same grid) can be interpolated with a single spline. The last dimension of `fcn` (and `bcoef`) is the output index. The interval search and the basis functions are then only computed once for all of the outputs when evaluating, which is faster than using a separate spline for each output (about 3x for 10 outputs in 1D and 3D). For example, in 2D with `nf` outputs:

```Fortran
type(bspline_2d) :: s
real(wp),dimension(nx,ny,nf) :: fcn  ! fcn(:,:,j) is output j
real(wp),dimension(nf) :: f
call s%initialize(x,y,fcn,kx,ky,iflag)
call s%evaluate(xval,yval,idx,idy,f,iflag)  ! f(j) is output j
```

The subroutine interface has the same overloads: `db*ink` with an extra dimension of `fcn` and `bcoef`, and `db*val` with an extra dimension of `bcoef` and an array `f`. Note that the multiple-output `db*val` routines take fewer work arguments than the single-output versions: there is no `w0` work array, and of the `inbv*` arguments only `inbvx` remains (`inbvy`, `inbvz`, ... are dropped; `iloy`, `iloz`, ... and `w1`, `w2`, ... are the same). For example, in 2D:

```fortran
real(wp),dimension(nx,ny,nf) :: bcoef
real(wp),dimension(nf) :: f
real(wp),dimension(ky) :: w1
call db2val(xval,yval,idx,idy,tx,ty,nx,ny,kx,ky,bcoef,f,iflag,inbvx,iloy,w1)
```

The `number_of_outputs` method returns `nf`. The methods that require a single output (e.g., `integral` and `roots` in 1D) return an error for a spline with more than one output.

## Derivative end conditions (1D)

By default, the splines use "not-a-knot" end conditions. In 1D, derivatives can be specified at the ends instead: `ibcl` and `ibcr` are the orders of the derivatives at `x(1)` and `x(nx)`, and `fbcl` and `fbcr` are their values. For example, a quintic spline (`kx=6`) with the 1st and 2nd derivatives specified at both ends:

```fortran
integer(ip),parameter :: n = nx + 4         ! number of coefficients: nx + size(ibcl) + size(ibcr)
real(wp),dimension(n) :: bcoef
real(wp),dimension(n+6) :: tx
real(wp),dimension(3*6) :: w0
call db1ink(x,nx,fcn,6_ip,[1_ip,2_ip],[1_ip,2_ip],[df1,d2f1],[dfn,d2fn],1_ip,tx,bcoef,iflag)
call db1val(xval,idx,tx,n,6_ip,bcoef,f,iflag,inbvx,w0)  ! note: n, not nx
```

The integer arguments are `integer(ip)`, so literals need the `_ip` kind for the generic interface to resolve. The rules are:

* The orders at each end are distinct and in the range `1` to `kx-1`, and there are at most `(kx-1)/2` of them at each end. A spline of even order `kx` with a knot at each interior data point takes `kx/2-1` conditions at each end (one for a cubic spline, two for a quintic). The number can be different at the two ends, including none (use the zero-size arrays `[integer(ip)::]` and `[real(wp)::]`). For example, a "natural" quintic spline has `ibcl = ibcr = [3_ip,4_ip]`, with zero values.
* The spline has `n = nx + size(ibcl) + size(ibcr)` coefficients and `n + kx` knots. Use `n` in place of `nx` when evaluating it. `kx >= 3`, `nx >= 2`, and `n >= kx` are required.
* The knot option is `1` (`kx`-fold knots at the end points) or `2` (knots placed symmetrically about the end points). Alternatively, the first and last `kx-1` knots can be given in the `tleft` and `tright` arrays (in place of the knot option).
* The error codes include 2003 and 2004 (an order is out of range or repeated), 2007 (the system is singular, e.g., the derivative of order `kx-1`, which is constant in a single polynomial piece, given at both ends), 2009 (`fbcl` or `fbcr` does not match `ibcl` or `ibcr`), and 2010 (more than `(kx-1)/2` conditions at one end).

There are also versions with scalar `ibcl`, `ibcr`, `fbcl`, `fbcr` (one condition at each end), which take `tx` of size `nx+kx+2` and `bcoef` of size `nx+2`.

In the object-oriented interface, `bspline_1d` has the same `initialize` methods and constructors:

```fortran
type(bspline_1d) :: s
call s%initialize(x,fcn,6_ip,[1_ip,2_ip],[1_ip,2_ip],[df1,d2f1],[dfn,d2fn],1_ip,iflag)
s = bspline_1d(x,fcn,6_ip,[3_ip,4_ip],[3_ip,4_ip],[0.0_wp,0.0_wp],[0.0_wp,0.0_wp],1_ip)  ! natural quintic
call s%initialize(x,fcn,kx,ibcl,ibcr,fbcl,fbcr,tleft,tright,iflag)  ! with the end knots
```

For multiple outputs, `fcn` is `(nx,nf)`, `bcoef` is `(n,nf)`, and `fbcl` and `fbcr` are `(size(ibcl),nf)` and `(size(ibcr),nf)`: the orders are the same for all the outputs, but each output has its own derivative values.

## Least squares fitting

The BSpline-Fortran library also exports the `defc` subroutine, which can be used to fit B-spline polynomials to 1D data using a weighted least squares method. The `dfc` subroutine also allows for equality and inequality constraints to be imposed on the fitted curve. These procedures are not yet available in the object oriented interface.

## Examples

See the [examples](https://github.com/jacobwilliams/bspline-fortran/tree/master/test) for more details. Note that, to compile and run some of the test programs, the [pyplot-fortran](https://github.com/jacobwilliams/pyplot-fortran) library  (which is used to generate plots) is required. This will automatically be downloaded by `FPM`.

## Compiling

The library can be compiled with recent versions the Intel Fortran Compiler and GFortran (and presumably any other Fortran compiler that supports modern standards).

### FPM

A `fpm.toml` file is provided for compiling bspline-fortran with the [Fortran Package Manager](https://github.com/fortran-lang/fpm). For example, to build:

```
fpm build --profile release
```

By default, the library is built with double precision (`real64`) real values and single precision (`int32`) integer values. Explicitly specifying the real or integer kinds can be done using the following processor flags:

Preprocessor flag | Kind  | Number of bytes
----------------- | ----- | ---------------
`REAL32`  | `real(kind=real32)`  | 4
`REAL64`  | `real(kind=real64)`  | 8
`REAL128` | `real(kind=real128)` | 16

Preprocessor flag | Kind  | Number of bytes
----------------- | ----- | ---------------
`INT8`  | `integer(kind=int8)`  | 1
`INT16`  | `integer(kind=int16)`  | 2
`INT32` | `integer(kind=int32)` | 4
`INT64` | `integer(kind=int64)` | 8

For example, to build a single precision version of the library, use:

```
fpm build --profile release --flag "-DREAL32"
```

To run the unit tests:

```
fpm test --profile release
```

To use `bspline-fortran` within your fpm project, add the following to your `fpm.toml` file:
```toml
[dependencies]
bspline-fortran = { git="https://github.com/jacobwilliams/bspline-fortran.git" }
```

or, to use a specific version:
```toml
[dependencies]
bspline-fortran = { git="https://github.com/jacobwilliams/bspline-fortran.git", tag = "7.3.0"  }
```

### CMake
A basic CMake configuration file is also included. To build the library:

```bash
 cmake -S. -Bbuild
 cmake --build build
```

By default, both the static and shared libraries are built. To build only one of them, turn the other one off. For example, to build only the shared library, replace the first CMake command with:

```bash
 cmake -S. -Bbuild -DBSPLINE_BUILD_STATIC_LIBS=OFF
```

Or, to build only the static library:

```bash
 cmake -S. -Bbuild -DBSPLINE_BUILD_SHARED_LIBS=OFF
```

For a debug build:
```bash
 cmake -S. -Bbuild -DCMAKE_BUILD_TYPE=DEBUG
```

To use the library in another CMake project, add it as a subdirectory and link to the `bspline-fortran-static` (or `bspline-fortran`, for the shared library) target:

```cmake
set(BSPLINE_BUILD_TESTING OFF CACHE BOOL "")
add_subdirectory(bspline-fortran)
target_link_libraries(my_program bspline-fortran-static)
```

## Dependencies

The library requires some [BLAS](https://netlib.org/blas/) routines, which are included. However, the user may also choose to link to an external BLAS library. This can be done by using the `HAS_BLAS` compiler directive. For example:

```
fpm build --compiler gfortran --flag "-DHAS_BLAS -lblas"
```

However, note that an external BLAS can only be used if the library is compiled with double precision (`real64`) reals. The included version of `drotmg` is always used, since the reference BLAS version has a bug that affects `dfc`.

## Documentation

The latest API documentation can be found [here](https://jacobwilliams.github.io/bspline-fortran/). This was generated from the source code using [FORD](https://github.com/Fortran-FOSS-Programmers/ford) (i.e. by running `ford ford.md`).

## License

The bspline-fortran source code and related files and documentation are distributed under a permissive free software [license](https://github.com/jacobwilliams/bspline-fortran/blob/master/LICENSE) (BSD-style).

### Keywords

* Bspline, spline, interpolation, data fitting, multivariate interpolation, multidimensional interpolation, integration

## See also

 * This library includes the public domain DBSPLIN and DTENSBS code from the [NIST Core Math Library](http://www.nist.gov/itl/math/mcsd-software.cfm) (CMLIB).
 * [SPLPAK](https://github.com/jacobwilliams/splpak) Multidimensional least-squares cubic spline fitting
 * [FINTERP](https://github.com/jacobwilliams/finterp) Multidimensional Linear Interpolation with Modern Fortran
 * [PCHIP](https://github.com/jacobwilliams/PCHIP) Piecewise Cubic Hermite Interpolation.
 * [Regridpack](https://github.com/jacobwilliams/regridpack) Linear or cubic interpolation for 1D-4D grids.
