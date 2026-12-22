! -*- f90 -*-
! The above directive tells f2py that this file is free form
!
! This file contains 2 fortran modules, FUN_PARMS and FORFUN.
! These modules contain general variable and function definitions for use 
! in multiple contexts.  They have been specifically formatted to compile
! both with general fortran compilers (e.g. gfortran), as well as the f2py
! python wrapper.
!
! To compile with gfortran:   gfortran -O3 -c forfun.f90
!       This produces object file forfun.o and mod files fun_parms.mod,
!       forfun.mod
!
! To compile with f2py:  f2py -c forfun.f90 -m forfun
!       This produces a shared library forfun.so that contains a *PYTHON* module
!       called forfun.  The python module 'forfun' contains 2 *FORTRAN* modules 
!       called fun_parms and forfun. See test_forfun.py for examples.
!
! Author: Stefan Giovan, stefangiovan@gmail.com

!{{{    MODULE FUN_PARMS
        module fun_parms
        implicit none
        integer, parameter :: dbl=kind(1.d0)
        real(dbl), parameter :: pi = 3.141592653589793_dbl
        end module fun_parms
!}}}

!{{{    MODULE: FORFUN
        module forfun
        implicit none
        contains

!{{{    FUNCTION: RANDI 
!       Returns a random integer from the interval [mini,maxi]
        function randi(mini,maxi)
        use fun_parms
        implicit none
        integer, intent(in) :: mini, maxi
        integer :: randi
        real(dbl) :: rnd
        call random_number(rnd)
        randi = int(rnd*(maxi+1-mini))+mini
        end function randi
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: RANDR 
!       Return a random real(dbl) from the interval [minr,maxr)
        function randr(minr,maxr)
        use fun_parms
        implicit none
        real(dbl), intent(in) :: minr,  maxr
        real(dbl) :: randr, rnd
        call random_number(rnd)
        randr =  (rnd*(maxr-minr))+minr
        end function randr
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: RANDVEC 
!       Return a randomly oriented unit vector
        function randvec()
        use fun_parms
        implicit none
        real(dbl) :: randvec(3), rnd
        real(dbl) :: phi,theta,ct,st,cp,sp
        call random_number(rnd)
        phi = rnd*2._dbl*pi
        call random_number(rnd)
        theta = acos(2._dbl*rnd-1._dbl)
        ct = cos(theta)
        st = sin(theta)
        cp = cos(phi)
        sp = sin(phi)
        randvec(1) = -cp*st
        randvec(2) = sp*st
        randvec(3) = ct
        end function randvec
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: MEAN 
!       Return mean of real(dbl) array x(n)
        function mean(n,x)
        use fun_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: x(n)
        real(dbl) :: mean
        mean = sum(x)/dble(n)
        end function mean
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: CROSS 
!       Return cross product of two vectors
        function cross(a,b)
        use fun_parms
        implicit none
        real(dbl), intent(in) :: a(3), b(3)
        real(dbl) :: cross(3)
        cross(1) = a(2)*b(3) - a(3)*b(2)
        cross(2) = a(3)*b(1) - a(1)*b(3)
        cross(3) = a(1)*b(2) - a(2)*b(1)
        end function cross
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: ROTMAT 
!       Return rotation matrix for CCW rotation about arbitrary axis/angle
        function rotmat(axis,ang)
        use fun_parms
        implicit none
        real(dbl), intent(in) :: ang, axis(3)
        real(dbl) :: rotmat(3,3), ca, sa, ax(3)
        ax = axis/sqrt(sum(axis**2)) ! normalized axis
        ca = cos(ang)
        sa = sin(ang)
        rotmat(1,1) = ca + ax(1)**2._dbl*(1._dbl-ca)
        rotmat(2,1) = ax(2)*ax(1)*(1._dbl-ca) + ax(3)*sa
        rotmat(3,1) = ax(3)*ax(1)*(1._dbl-ca) - ax(2)*sa
        rotmat(1,2) = ax(1)*ax(2)*(1._dbl-ca) - ax(3)*sa
        rotmat(2,2) = ca + ax(2)**2._dbl*(1._dbl-ca)
        rotmat(3,2) = ax(3)*ax(2)*(1._dbl-ca) + ax(1)*sa
        rotmat(1,3) = ax(1)*ax(3)*(1._dbl-ca) + ax(2)*sa
        rotmat(2,3) = ax(2)*ax(3)*(1._dbl-ca) - ax(1)*sa
        rotmat(3,3) = ca + ax(3)**2._dbl*(1._dbl-ca)
        end function rotmat
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: XCORR 
!       Return cross correlation between two signals
        function xcorr(n,a,b,nlags)
        use fun_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: a(n), b(n)
        integer, intent(in) :: nlags
!f2py   integer, intent(in), optional :: nlags=n-1
        real(dbl) :: xcorr(nlags+1)
        real(dbl) :: mua, mub
        integer :: ilag
        if (size(a).ne.size(b)) then
          write(*,*) 'Sizes of arrays must be equal.'
          stop
        endif
        if (nlags.gt.n-1) then
          write(*,*) 'nlags cannot be > n-1'
          stop
        endif
        mua = mean(n,a)
        mub = mean(n,b)
        do ilag = 0,nlags
          xcorr(ilag+1) = mean(n-ilag, (a(1:n-ilag)-mua)*(b(ilag+1:n)-mub))
        enddo
        end function xcorr
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: SORT 
!       Return an array(dbl) sorted from lowest to highest value, and return the
!       order of the original array
        subroutine sort(n, a, sorted, order)
        use fun_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: a(n)
        integer, intent(out) :: order(n)
        real(dbl), intent(out) :: sorted(n)
        integer :: loc, i, j, tmpint
        real(dbl) :: tmpdbl, amin
        sorted = a
        do i=1, n
          order(i) = i
        enddo
        do i = 1, n-1       ! except for the last
          amin = sorted(i)  ! assume element i is the min
          loc = i           ! record its position
          do j = i+1, n     ! search elements i+1:n 
            if (sorted(j).lt.amin) then  ! if less than the min?
              amin  = sorted(j)          ! Yes, a new minimum found
              loc = j                    ! record its position
            endif
          enddo
          ! loc is the now the element min value i:n, swap it with i
          tmpdbl = sorted(i)
          sorted(i) = sorted(loc)
          sorted(loc) = tmpdbl
          tmpint = order(i)
          order(i) = order(loc)
          order(loc) = tmpint
        enddo
        end subroutine sort
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: DET3 
!       Return determinant of a 3x3 matrix
        function det3(a)
        use fun_parms
        implicit none
        real(dbl), intent(in) :: a(3,3)
        real(dbl) :: det3
        det3 = a(1,1)*a(2,2)*a(3,3) + a(1,2)*a(2,3)*a(3,1) + &
              &a(1,3)*a(2,1)*a(3,2) - a(1,3)*a(2,2)*a(3,1) - &
              &a(1,2)*a(2,1)*a(3,3) - a(1,1)*a(2,3)*a(3,2)
        end function det3
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: DET 
!       Return determinant of a nxn matrix
        function det(n,a)
        use fun_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: a(n,n)
        integer :: i, k, k1, j
        real(dbl) :: det, atmp(n,n), s, r, p
        atmp=a
        p=1.0_dbl
        det = 0._dbl
        do k=1, n-1
          k1=k+1
          s=atmp(k,k)
          j=k
          do i=k1,n
            r=atmp(i,k)
            if (abs(r).gt.abs(s)) then
              s=r
              j=i
            endif
          enddo
          if (s.eq.0.0_dbl) return
          if (j.ne.k) then
            do i=k, n
              r=atmp(k,i)
              atmp(k,i)=atmp(j,i)
              atmp(j,i)=r
            enddo
            p=-p
          endif
          atmp(k,k1:n)=atmp(k,k1:n)/s
          do i=k1,n
            atmp(i,k1:n)=atmp(i,k1:n)-atmp(k,k1:n)*atmp(i,k)
          enddo
          p=p*s
        enddo
        det=p*atmp(n,n)
        end function det
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: SEGDIST 
!       Return closest distance between two line segments
        function segdist(p1, p2, p3, p4)
        use fun_parms
        implicit none
        real(dbl), intent(in) :: p1(3), p2(3), p3(3), p4(3)
        real(dbl) :: segdist, w(3), u1(3), u2(3), a, b, c, d, e
        real(dbl) :: sd, sn, td, tn, sc, tc
        u1 = p2 - p1
        u2 = p4 - p3
        w = p1 - p3
        a = sum(u1**2)
        b = sum(u1*u2)
        c = sum(u2**2)
        d = sum(w*u1)
        e = sum(w*u2)
        sd = a*c - b**2
        td = a*c - b**2
        if (sd.lt.0._dbl) then
          sn = 0._dbl
          sd = 1._dbl
          tn = e
          td = c
        else
          sn = b*e - c*d
          tn = a*e - b*d
          if (sn.lt.0._dbl) then
            sn = 0._dbl
            tn = e
            td = c
          elseif (sn.gt.sd) then
            sn = sd
            tn = e+b
            td = c
          endif
        endif
        if (tn.lt.0._dbl) then
          tn = 0._dbl
          if (-d.lt.0._dbl) then
            sn = 0._dbl
          elseif (-d.gt.a) then
            sn = sd
          else
            sn = -d
            sd = a
          endif
        elseif (tn.gt.td) then
          tn = td
          if ((-d+b).lt.0._dbl) then
            sn = 0._dbl
          elseif ((-d+b).gt.a) then
            sn = sd
          else
            sn = -d+b
            sd = a
          endif
        endif
        sc = sn/sd
        tc = tn/td
        segdist = sqrt(sum((w + sc*u1 - tc*u2)**2))
        end function segdist
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: SEGMENT_INTERSECT_TRIANGLE 
!       Returns 1 if a triangle (p1,p2,p3) and line segment (p4,p5) intersect
!       Returns 0 if no interesection
        function segment_intersect_triangle(p1,p2,p3,p4,p5)
        use fun_parms
        implicit none
        real(dbl), intent(in) :: p1(3), p2(3), p3(3), p4(3), p5(3)
        integer :: segment_intersect_triangle
        real(dbl) :: nvec(3), p(2), v0(2), v1(2), v2(2)
        real(dbl) :: dot00, dot01, dot02, dot11, dot12, denom, u, v, s
        ! define normal vector of plane defined by pts 1-3
        nvec = cross(p3-p1,p2-p1)
        nvec = nvec/sqrt(sum(nvec**2))
        ! s gives location of where line intersects plane
        s = sum(nvec*(p1-p4))/sum(nvec*(p5-p4))
        if (s.lt.0.or.s.gt.1) then
          !! s<0: segment directed away from plane; s>1: segment doesn't reach plane
          !! => segment doesn't intersect plane,
          !! therefore it doesn't intersect the triangle
          segment_intersect_triangle = 0
          return
        else
          ! is point of intersection p within triangle?
          p = p4(1:2)+s*(p5(1:2)-p4(1:2))  ! p includes only components 1 and 2 of the vectors
          v0 = p3(1:2) - p1(1:2)
          v1 = p2(1:2) - p1(1:2)
          v2 = p - p1(1:2)
          dot00 = sum(v0*v0)
          dot01 = sum(v0*v1)
          dot02 = sum(v0*v2)
          dot11 = sum(v1*v1)
          dot12 = sum(v1*v2)
          denom = (dot00 * dot11 - dot01 * dot01)
          u = (dot11 * dot02 - dot01 * dot12) / denom
          v = (dot00 * dot12 - dot01 * dot02) / denom
          if ((u.gt.0).and.(v.ge.0).and.(u+v.lt.1)) then
              segment_intersect_triangle = 1  ! segment intersects triangle
          else
              segment_intersect_triangle = 0  ! does not intersect
          endif
        endif
        end function segment_intersect_triangle
!}}}
!------------------------------------------------------------------------------
        end module forfun
!}}}
