! -*- f90 -*-
! The above directive tells f2py that this file is free form
!
! This file contains 2 fortran modules, FWLC_PARMS and FWLC.
! These modules contain functions specifically for use in the worm-like chain
! DNA model.  They have been specifically formatted to compile both with
! general fortran compilers (e.g. gfortran) and the f2py python wrapper.
!
! To compile with gfortran:
!   gfortran -O3 -c -DSCOIL cross.c homfly1_21.c polynomesAZ.c forfun.f90 fwlc.f90
!
! To compile with f2py:
!   f2py -c -DSCOIL cross.c homfly1_21.c polynomesAZ.c forfun.f90 fwlc.f90 -m fwlc
!
! The "-DSCOIL cross.c homfly1_21.c polynomesAZ.c" stuff is for homfly
! calculations.  The program will compile without this part but will not be able
! to compute homfly polynomials.
!
! Author: Stefan Giovan, stefangiovan@gmail.com

!{{{    MODULE: FWLC_PARMS
        module fwlc_parms
        implicit none
        integer, parameter :: dbl = kind(1.d0)
        real(dbl), parameter :: pi = 3.141592653589793_dbl
        real(dbl), parameter :: twopi = 6.283185307179586_dbl
        real(dbl), parameter :: twopi2 = 19.739208802178716_dbl
        ! maximum allowed length of gauss code (string)
        integer, parameter :: len_gauss_max = 1000
        ! maximum allowed length of homfly polynomial (string)
        integer, parameter :: len_homfly_max = 1000
        end module fwlc_parms
!}}}

!{{{    MODULE: FWLC
        module fwlc
        implicit none
        contains

!{{{    FUNCTION: UNKNOT
!       Returns coordinates for a planar N-gon
        function unknot(n)
        use fwlc_parms
        implicit none
        integer, intent(in) :: n
        real(dbl) :: unknot(3,n)
!f2py   depend(n) :: unknot(3,n)
        real(dbl) :: ndbl, idbl, radius
        integer :: i
        ndbl = dble(n)
        radius = 1._dbl/(2._dbl*sin(pi/ndbl))
        do i=1,n
          idbl = dble(i)
          unknot(1,i) = radius*cos(twopi*(idbl-1._dbl)/ndbl)
          unknot(2,i) = radius*sin(twopi*(idbl-1._dbl)/ndbl)
          unknot(3,i) = 0._dbl
        enddo
        end function unknot
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: SEGMENT_VECTORS
!       Returns segment vectors and lengths
        subroutine segment_vectors(n,r,bvec,blen)
        use fwlc_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        real(dbl), intent(out) :: blen(n), bvec(3,n)
        integer :: i
        do i=1,n-1
          bvec(:,i) = r(:,i+1)-r(:,i)
          blen(i) = sqrt(sum(bvec(:,i)**2))
          bvec(:,i) = bvec(:,i)/blen(i)
        enddo
        bvec(:,n) = r(:,1)-r(:,n)
        blen(n) = sqrt(sum(bvec(:,n)**2))
        bvec(:,n) = bvec(:,n)/blen(n)
        end subroutine segment_vectors
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: segment_frames
!       Returns segment vectors and x,y frames
        subroutine segment_frames(n,r,bvec,blen,xvec,yvec)
        use fwlc_parms
        use forfun, only: cross
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        real(dbl), intent(out) :: blen(n), bvec(3,n)
        real(dbl), intent(out) :: xvec(3,n), yvec(3,n)
!f2py   depend(n) :: blen(n), bvec(3,n), xvec(3,n), yvec(3,n)
        integer :: i
        real(dbl) :: cm(3)
        cm = sum(r,2)/dble(n)
        call segment_vectors(n,r,bvec,blen)
        do i=1,n
          yvec(:,i) = cross(r(:,i)-cm,bvec(:,i))
          yvec(:,i) = yvec(:,i)/sqrt(sum(yvec(:,i)**2)) ! normalized
          xvec(:,i) = cross(yvec(:,i),bvec(:,i))
        enddo
        end subroutine segment_frames
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: INTERNAL_COORDS
!       Returns internal coordinate parameters
        subroutine get_coef(n,r,coef)
        use fwlc_parms
        use forfun, only: cross
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        real(dbl), intent(out) :: coef(6,n)
!f2py   depend(n) :: coef(6,n)
        real(dbl) :: bvec(3,n), blen(n), xvec(3,n), yvec(3,n)
        integer :: i
        call segment_frames(n,r,bvec,blen,xvec,yvec)
        do i = 1,n-1
          coef(1,i) = sum(bvec(:,i+1)*xvec(:,i))
          coef(2,i) = sum(bvec(:,i+1)*yvec(:,i))
          coef(3,i) = sum(bvec(:,i+1)*bvec(:,i))
        enddo
        coef(1,n) = sum(bvec(:,1)*xvec(:,n))
        coef(2,n) = sum(bvec(:,1)*yvec(:,n))
        coef(3,n) = sum(bvec(:,1)*bvec(:,n))
        coef(4,1) = sum(bvec(:,n)*xvec(:,1))
        coef(5,1) = sum(bvec(:,n)*yvec(:,1))
        coef(6,1) = sum(bvec(:,n)*bvec(:,1))
        do i = 2,n
          coef(4,i) = sum(bvec(:,i-1)*xvec(:,i))
          coef(5,i) = sum(bvec(:,i-1)*yvec(:,i))
          coef(6,i) = sum(bvec(:,i-1)*bvec(:,i))
        enddo
        end subroutine get_coef
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: WLC_ENERGY
!       Returns energy for given wormlike chain configuration
        subroutine wlc_energy(n,r,coef0,cb,cs,ctw,lambda,wr,dlk,&
                             &utot,uint,ubend,ustretch,utwist,ubias)
        use fwlc_parms
        use forfun, only:cross
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n), coef0(6,n)
        real(dbl), intent(in) :: cb, cs, ctw, lambda, wr, dlk
        real(dbl), intent(out) :: utot, uint, ubend, ustretch, utwist
        real(dbl) :: blen(n), b(3,n), x(3,n), y(3,n)
        real(dbl) :: a(3), a_0(3), c(3), c_0(3), costheta(n)
        integer :: i
        !
        real(dbl), intent(out) :: ubias       
        integer :: nreco                       
        real(dbl) :: u0, epsilon, radius
        real(dbl) :: m1(3), m2(3), aa(3)
        real(dbl) :: distance

        if (lambda.lt.0._dbl) then                    ! only need segment vectors
          call segment_vectors(n,r,b,blen)
        else
          call segment_frames(n,r,b,blen,x,y)
        endif
        costheta(1:n-1) = sum(b(:,2:n)*b(:,1:n-1),1)  ! cos(theta_i) = bvec(i+1) * bvec(i) for i=1,...,n-1
        costheta(n) = sum(b(:,1)*b(:,n),1)

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
        !
        ! regular ubend
        ! ubend = cb*sum(1.0_dbl-costheta)

        ! ubend for chain with 110 deg reco segments
        nreco = 58
        ubend = 0.0_dbl

        do i=2,nreco-3
           ubend=ubend + cb*(1.0_dbl-costheta(i))
        enddo
        do i=nreco+1,n-2
           ubend=ubend + cb*(1.0_dbl-costheta(i))
        enddo
        ubend=ubend + 1000.0_dbl * (1.0_dbl-costheta(n-1))       &  
                  & + 1000.0_dbl * (1.0_dbl-costheta(1))         &
                  & + 1000.0_dbl * (1.0_dbl-costheta(nreco-2))   &
                  & + 1000.0_dbl * (1.0_dbl-costheta(nreco))
        ubend=ubend + 1000.0_dbl * 0.5_dbl * (costheta(n)-0.707107_dbl)**2  &    ! cos(45 deg) = 0.707107
                  & + 1000.0_dbl * 0.5_dbl * (costheta(nreco-1)-0.707107_dbl)**2
        !
        m1 = r(:,1)
        m2 = r(:,nreco)
        aa = m2-m1
        distance = sqrt(sum(aa**2))
        !
        epsilon = 200.0_dbl   ! bias potential
        radius = 5.0_dbl
        u0 = - epsilon / (3.0_dbl * radius)
        if (distance<radius) then
           ubias = u0
        else
           ubias = - epsilon * radius**2 / (3.0_dbl * distance**3) &
                 & + epsilon * radius / distance**2  &
                 & - epsilon / distance
        endif

        ! ubend = 0.0_dbl         ! ubend for chain with straight G-segment
        !do i=2,n-2               ! 
        !   ubend=ubend + cb*(1.0_dbl-costheta(i))
        !enddo
        !ubend=ubend + 1000.0_dbl * (1.0_dbl-costheta(n-1)) &
        !          & + 1000.0_dbl * (1.0_dbl-costheta(n))   &
        !          & + 1000.0_dbl * (1.0_dbl-costheta(1))

        !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! end 

        ustretch = 0.5_dbl*cs*sum( (blen-1._dbl)**2 )
        uint = 0._dbl
        if (lambda.ge.0._dbl) then
          do i=1,n
            ! a = b(:,i-1)
            if (i.eq.1) then
              a=b(:,n)
            else
              a=b(:,i-1)
            endif
            ! c = b(:,i+1)
            if (i.eq.n) then
              c=b(:,1)
            else
              c=b(:,i+1)
            endif
            ! a_0 and c_0 are equilibrium positions of a and c
            c_0 = coef0(1,i)*x(:,i) + coef0(2,i)*y(:,i) + coef0(3,i)*b(:,i)
            a_0 = coef0(4,i)*x(:,i) + coef0(5,i)*y(:,i) + coef0(6,i)*b(:,i)
            ! calculate uint
            uint = uint + 0.5_dbl*cb*(2._dbl-sum(a*a_0)-sum(c*c_0))
          enddo
        endif
        utwist = 0._dbl
        if (lambda.lt.0._dbl.and.ctw.gt.0._dbl) then
          utwist = (twopi2*ctw/dble(n))*(dlk-wr)**2
        endif
        if (lambda.lt.0._dbl) then
          utot = ubend+ustretch+utwist+ubias              
        elseif (lambda.ge.0._dbl.and.lambda.lt.1._dbl) then
          utot = (1._dbl-lambda)*ubend + lambda*uint + ustretch
        else
          utot = lambda*(uint + ustretch)
        endif
        end subroutine wlc_energy
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: WLC_HESS
!       Calculate hessian of WLC_ENERGY
        function wlc_hess(n,r,cb,cs,lambda)
        use fwlc_parms
        implicit none
        real(dbl), parameter :: dstep = 1e-3_dbl
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        real(dbl), intent(in) :: cb, cs, lambda
        real(dbl) :: wlc_hess(3*n,3*n)
!f2py   depend(n) :: wlc_hess(3*n,3*n)
        real(dbl) :: uint,ubend,ustretch,utwist,ubias       
        real(dbl) :: bvec(3,n), blen(n), xvec(3,n), yvec(3,n)
        real(dbl) :: upp, upn, unp, unn, dxp, dxn, coef0(6,n)
        real(dbl) :: dxn_num, dxp_num
        real(dbl) :: rpp(3,n), rpn(3,n), rnn(3,n), rnp(3,n)
        integer :: ix, jx, ri, rj, ra, rb
!        call internal_coords(n,r,bvec,blen,coef0,xvec,yvec)
        wlc_hess = 0._dbl
        do ix = 1,3*n
        do jx = ix,3*n
          ri = (ix+2)/3
          rj = (jx+2)/3
          ra = ix - (3*ri-2) + 1
          rb = jx - (3*rj-2) + 1
          !print *, 'ix, jx:  ',ix, jx
          !print *, 'ra, rb:  ',ra, rb
          !print *, 'ri, rj:  ',ri, rj
          !read(*,*)
          rpp = r
          rnn = r
          rpn = r
          rnp = r
          rpp(ra,ri) = rpp(ra,ri)+dstep
          rpp(rb,rj) = rpp(rb,rj)+dstep
          rnn(ra,ri) = rnn(ra,ri)-dstep
          rnn(rb,rj) = rnn(rb,rj)-dstep
          rpn(ra,ri) = rpn(ra,ri)+dstep
          rpn(rb,rj) = rpn(rb,rj)-dstep
          rnp(ra,ri) = rnp(ra,ri)-dstep
          rnp(rb,rj) = rnp(rb,rj)+dstep
          call wlc_energy(n,rpp,coef0,cb,cs,0._dbl,lambda,0._dbl,0._dbl,&
                         &upp,uint,ubend,ustretch,utwist,ubias)             
          call wlc_energy(n,rpn,coef0,cb,cs,0._dbl,lambda,0._dbl,0._dbl,&
                         &upn,uint,ubend,ustretch,utwist,ubias)             
          call wlc_energy(n,rnp,coef0,cb,cs,0._dbl,lambda,0._dbl,0._dbl,&
                         &unp,uint,ubend,ustretch,utwist,ubias)             
          call wlc_energy(n,rnn,coef0,cb,cs,0._dbl,lambda,0._dbl,0._dbl,&
                         &unn,uint,ubend,ustretch,utwist,ubias)             
          dxp_num = (upp-upn)
          dxp = dxp_num/(2._dbl*dstep)
          dxn_num = (unp-unn)
          dxn = dxn_num/(2._dbl*dstep)
          wlc_hess(ix,jx) = (dxp-dxn)/(2._dbl*dstep)
          if (ix.ne.jx) wlc_hess(jx,ix)=wlc_hess(ix,jx)
        enddo
        enddo
        end function wlc_hess
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: FIND_CROSSINGS
!       Return details about knot crossings, for determining knot-type and writhe
        subroutine find_crossings(n,r,ncross,crossdat)
        use fwlc_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        integer, intent(out) :: ncross
        real(dbl), intent(out) :: crossdat(4,n*n)
        real(dbl) :: x1x3, y1y3, x2x1, y2y1, x4x3, y4y3
        real(dbl) :: s, t, denom, rcp(3,n+1), crx, z1, z2
        integer :: i, j
        real(dbl) :: q1(3), q2(3), q3(3), q4(3)   ! 
        real(dbl) :: mi(3), mj(3)   ! 
        real(dbl) :: li, lj, dist   ! 
        rcp(:,1:n) = r
        rcp(:,n+1) = r(:,1)
        ncross = 0 ! number of crossings found thus far
        crossdat = 0
        !
        ! ***************************************   
        !
        ! Starting with segment #1 and working around the chain
        !
        do i = 1,n-2
            do j = i+2,n
        !!@ do i = 1,n-4      ! 
            !!@ do j = i+4,n  ! 
            if (i.eq.1.and.j.eq.n) cycle
            !!@ if (i.eq.1.and.j.eq.n-1) cycle  ! 
            !!@ if (i.eq.1.and.j.eq.n-2) cycle  ! 
            !!@ if (i.eq.2.and.j.eq.n) cycle    ! 
            !!@ if (i.eq.2.and.j.eq.n-1) cycle  ! 
            !!@ if (i.eq.3.and.j.eq.n) cycle    ! 
            ! Do segments i and j intersect in the 2D-projection?
            x1x3 = rcp(1,i) - rcp(1,j)
            y1y3 = rcp(2,i) - rcp(2,j)
            x2x1 = rcp(1,i+1) - rcp(1,i)
            x4x3 = rcp(1,j+1) - rcp(1,j)
            y2y1 = rcp(2,i+1) - rcp(2,i)
            y4y3 = rcp(2,j+1) - rcp(2,j)
            denom = y4y3*x2x1 - x4x3*y2y1
            !
            !!!!!  avoid denom = 0 !!!!!
            !
            q1(1) = rcp(1,i)
            q1(2) = rcp(2,i)
            q1(3) = 0.0_dbl
            !
            q2(1) = rcp(1,i+1)
            q2(2) = rcp(2,i+1)
            q2(3) = 0.0_dbl
            !
            q3(1) = rcp(1,j)
            q3(2) = rcp(2,j)
            q3(3) = 0.0_dbl
            !
            q4(1) = rcp(1,j+1)
            q4(2) = rcp(2,j+1)
            q4(3) = 0.0_dbl
            !
            mi = 0.5_dbl*(q1+q2)  ! midpoint of segment i in xy-projection
            mj = 0.5_dbl*(q3+q4)  ! midpoint of segment j in xy-projection
            !
            li = sqrt(sum((q1-q2)**2))    ! length of segment i in xy-projection
            lj = sqrt(sum((q3-q4)**2))    ! length of segment j in xy-projection
            dist = sqrt(sum((mi-mj)**2))  ! distance b/w midpoints of segments i, j in xy-projection
            if (dist.gt.0.5_dbl*(li+lj)) then       ! distance b/w segments in xy-projection too large, cannot intersect
               cycle
            endif
            if (abs(denom).gt.1.0D-14) then
               s = (x4x3*y1y3 - y4y3*x1x3)/denom
               t = (x2x1*y1y3 - y2y1*x1x3)/denom
            else
               write(*,*) 'denom in subroutine FIND_CROSSINGS too small'
               stop
            endif
            !!!!! END  *****
            !
            if ((s.gt.0._dbl).and.(s.lt.1._dbl).and.&
                &(t.gt.0._dbl).and.(t.lt.1._dbl)) then
               ! segments do intersect, save intersection info
               z1 = rcp(3,i) + s*(rcp(3,i+1)-rcp(3,i))
               z2 = rcp(3,j) + t*(rcp(3,j+1)-rcp(3,j))
               crx = (rcp(1,i+1)-rcp(1,i))*(rcp(2,j+1)-rcp(2,j)) &
                   & - (rcp(2,i+1)-rcp(2,i))*(rcp(1,j+1)-rcp(1,j))
               ncross = ncross + 1
               crossdat(1,ncross) = i+s
               crossdat(2,ncross) = j+t
               crossdat(3,ncross) = (z1-z2)
               crossdat(4,ncross) = sign(1._dbl,crx*(z1-z2))
            endif
          enddo
        enddo
        end subroutine find_crossings
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: WRITHE
!       Return writhe of 3D space curve
        !  replace variables nx, xdat with ncross, crossdat to avoid possible conflict of variable names
        ! function writhe(n,r,nx,xdat)
        function writhe(n,r,ncross,crossdat)
        use fwlc_parms
        use forfun, only: cross
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        integer, intent(in) :: ncross
        real(dbl), intent(in) :: crossdat(4,ncross)
        real(dbl) :: writhe != TwD+WrD-Tw
        integer :: i
        real(dbl) :: rcp(3,n+1), uvw(3,n), v1(3,n), v2(3,n+2), v3(3,n)
        real(dbl) :: p1(3,n), p2(3,n), twd, tw, wrd
        real(dbl) :: norm   ! 
        real(dbl) :: arg    ! 
        rcp(:,1:n) = r
        rcp(:,n+1) = r(:,1)
        wrd = sum(crossdat(4,1:ncross))
        uvw = rcp(:,2:n+1) - rcp(:,1:n)
        v1(:,1) = uvw(:,n)
        v1(:,2:n) = uvw(:,1:n-1)
        v2 = uvw
        v3(:,1:n-1) = uvw(:,2:n)
        v3(:,n) = uvw(:,1)
        do i=1,n
          !!!!!  avoid norm = 0 !!!!!
          p1(:,i) = cross(v1(:,i),v2(:,i))
          norm = sqrt(sum(p1(:,i)**2))  ! norm of p1
          if (norm.gt.1.0D-14) then
             p1(:,i) = p1(:,i)/norm     ! norm big enough, ok
          else
             v2(:,n+1) = v2(:,1)
             p1(:,i) = cross(v1(:,i),v2(:,i+1))  ! norm too small, try v2(i+1)
             norm = sqrt(sum(p1(:,i)**2))
             if (norm.gt.1.0D-14) then
                p1(:,i) = p1(:,i)/norm  ! norm big enough, ok
             else
                v2(:,n+2) = v2(:,2)
                p1(:,i) = cross(v1(:,i),v2(:,i+2))   ! norm still too small, try v2(i+2)
                norm = sqrt(sum(p1(:,i)**2))
                if (norm.gt.1.0D-14) then
                   p1(:,i) = p1(:,i)/norm  ! norm big enough, ok
                else
                   p1(:,i) = cross(v1(:,i),(/1.0_dbl,0.0_dbl,0.0_dbl/))  ! norm still too small, try v2=(1,0,0)
                   norm = sqrt(sum(p1(:,i)**2))
                   if (norm.gt.1.0D-14) then
                      p1(:,i) = p1(:,i)/norm  ! norm big enough, ok
                   else
                      p1(:,i) = cross(v1(:,i),(/0.0_dbl,1.0_dbl,0.0_dbl/)) ! norm still too small, try v2=(0,1,0)
                      norm = sqrt(sum(p1(:,i)**2))
                      if (norm.gt.1.0D-14) then
                         p1(:,i) = p1(:,i)/norm  ! norm big enough, ok
                      else
                         write(*,*) 'norm in function WRITHE too small'
                         stop
                      endif
                   endif
                endif
             endif
          endif
          !!!!! END  !!!!!
        enddo
        p2(:,1:n-1) = p1(:,2:n)
        p2(:,n) = p1(:,1)
        twd = 0._dbl
        do i = 1,n
          if (p1(3,i)*p2(3,i).lt.0._dbl) then
            twd = twd+0.5_dbl*sign(1._dbl,sum(p1(:,i)*v3(:,i)))
          endif
        enddo
        tw=0.0_dbl
        do i=1,n
           !!!!!  !!!!!
           arg = sum(p1(:,i)*p2(:,i))     ! avoid argument of acos to be outside [-1,1] - doesn't work
           !!@ if (arg.ge.1.0_dbl) then
           !!@    arg = 1.0_dbl
           !!@ else if (arg.le.-1.0_dbl) then
           !!@    arg = -1.0_dbl
           !!@ endif
           tw = tw + acos(arg) * &
              & sign(1._dbl,sum(p1(:,i)*v3(:,i)))/(twopi)
           !!!!! END  !!!!!
        enddo
        !!@
        !!@ original version, works
        !!@ do i=1,n
        !!@    tw=tw+acos(sum(p1(:,i)*p2(:,i)))*&
        !!@        sign(1._dbl,sum(p1(:,i)*v3(:,i)))/(twopi)
        !!@ enddo
        !!@
        !!@
        !!@ do i=1,n
        !!@ !!!!!  !!!!!
        !!@    arg = sum(p1(:,i)*p2(:,i))     ! avoid argument of acos to be outside [-1,1]
        !!@    if (arg.gt.1.0_dbl) then
        !!@       cycle
        !!@    else if (arg.lt.-1.0_dbl) then
        !!@       tw = tw + &
        !!@       & pi * sign(1._dbl,sum(p1(:,i)*v3(:,i)))/(twopi)
        !!@    else
        !!@       tw = tw + acos(arg) * &
        !!@       & sign(1._dbl,sum(p1(:,i)*v3(:,i)))/(twopi)
        !!@    endif
        !!@ !!!!! END  !!!!!
        !!@ enddo
        !!@
        writhe = twd+wrd-tw
        end function writhe
!}}}
!------------------------------------------------------------------------------
!{{{    FUNCTION: ALEX
!       Return product of Alexander polynomials P(t) = A(t)*A(1/t)
        !  replace variables nx, xdat with ncross, crossdat to avoid possible conflict of variable names
        ! function alex(nx,xdat)
        function alex(ncross,crossdat)
        use fwlc_parms
        use forfun, only : det, sort
        implicit none
        real(dbl), parameter :: alext=-1.1_dbl
        integer, intent(in) :: ncross
        real(dbl), intent(in) :: crossdat(4,ncross)
        integer :: i,j,iarc,jarc,karc,order(ncross)
        real(dbl) :: over(ncross), under(ncross), arc(ncross)
        real(dbl) :: amat(ncross,ncross), bmat(ncross,ncross)
        real(dbl) :: adet, bdet, alex
        ! label over/under crossings
        !
        !!!!!!!!!!!!  if ncross=0 or ncross=1 => alex=1
        if (ncross.eq.0) then
          alex = 1.000000222222_dbl   ! label alex, return
          return
        else if (ncross.eq.1) then
          alex = 1.000000555555_dbl   ! label alex, return
          return
        endif
        !!!!!!!!!!!! end 
        !
        do i=1,ncross
          if (crossdat(3,i).gt.0._dbl) then
            over(i) = crossdat(1,i)
            under(i) = crossdat(2,i)
          else
            over(i) = crossdat(2,i)
            under(i) = crossdat(1,i)
          endif
        enddo
        ! arc #i begins at segment arc(i-1) and ends at arc(i)
        call sort(ncross,under,arc,order)
        amat = 0._dbl; bmat = 0._dbl
        iarc=0; jarc=0; karc=0
        ! number arcs for each crossing
        do i=1,ncross ! for crossing #i
          ! arci = over crossing arc
          if (over(i).gt.arc(ncross)) then
            iarc=1
          else
            do j=1,ncross
              if (over(i).gt.arc(j)) cycle
              iarc=j
              exit
            enddo
          endif
          ! entering(arcj) and exiting(arck) arcs
          do j=1,ncross
            if (under(i).ne.arc(j)) cycle
            jarc=j
            karc=j+1
            if (karc.eq.ncross+1) karc=1
            exit
          enddo
          ! fill in matrix
          if (crossdat(4,i).gt.0) then
            amat(i,iarc) = 1._dbl-alext
            amat(i,jarc) = -1._dbl
            amat(i,karc) = alext;
            bmat(i,iarc) = 1._dbl-1._dbl/alext
            bmat(i,jarc) = -1._dbl
            bmat(i,karc) = 1._dbl/alext
            if (iarc.eq.jarc) then
              amat(i,iarc) = -alext
              bmat(i,iarc) = -1._dbl/alext
            elseif (iarc.eq.karc) then
              amat(i,iarc) = 1._dbl
              bmat(i,iarc) = 1._dbl
            endif
          else
            amat(i,iarc) = 1._dbl-alext
            amat(i,jarc) = alext;
            amat(i,karc) = -1._dbl
            bmat(i,iarc) = 1._dbl-1._dbl/alext
            bmat(i,jarc) = 1._dbl/alext
            bmat(i,karc) = -1._dbl
            if (iarc.eq.jarc) then
              amat(i,iarc) = 1._dbl
              bmat(i,iarc) = 1._dbl
            elseif (iarc.eq.karc) then
              amat(i,iarc) = -alext
              bmat(i,iarc) = -1._dbl/alext
            endif
          endif
        enddo
        ! calculate determinants
        adet = abs( det(ncross-1, amat(1:ncross-1,1:ncross-1)) )
        bdet = abs( det(ncross-1, bmat(1:ncross-1,1:ncross-1)) )
        alex = adet*bdet
        end function alex
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: GAUSS_CODE
!       Returns gauss code given crossing information
        !  replace variables nx, xdat with ncross, crossdat to avoid possible conflict of variable names
        ! subroutine gauss_code(nx,xdat,len_gauss,gauss)
        subroutine gauss_code(ncross,crossdat,len_gauss,gauss)
        use fwlc_parms
        use forfun, only : sort
        implicit none
        integer,   intent(in)  :: ncross
        real(dbl), intent(in)  :: crossdat(4,ncross)
        integer,   intent(out) :: len_gauss
        character(len=len_gauss_max), intent(out) :: gauss
        integer :: ix, order(2*ncross), xnum
        real(dbl) :: sint(2*ncross), dz(2*ncross), sgn(2*ncross)
        real(dbl) :: sorted(2*ncross)
        character :: dummy*10
        sint(1:ncross) = crossdat(1,:)
        sint(ncross+1:2*ncross) = crossdat(2,:)
        dz(1:ncross) = crossdat(3,:)
        dz(ncross+1:2*ncross) = -dz(1:ncross)
        sgn(1:ncross) = crossdat(4,:)
        sgn(ncross+1:2*ncross) = sgn(1:ncross)
        call sort(2*ncross,sint,sorted,order)
        gauss = '' ! Write Gauss Code
        do ix = 1,2*ncross
          if (dz(order(ix)).gt.0._dbl) then
            gauss = trim(gauss)//'a'
          else
            gauss = trim(gauss)//'b'
          endif
          xnum = mod(order(ix),ncross)
          if (xnum.eq.0) xnum = ncross
          write(dummy,'(I5)') xnum
          gauss = trim(gauss)//trim(adjustl(dummy))
          if (sgn(order(ix)).gt.0) then
            gauss = trim(gauss)//'+'
          else
            gauss = trim(gauss)//'-'
          endif
        enddo
        len_gauss = len_trim(gauss)
        end subroutine gauss_code
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: HOMFLY
!       Returns Homfly polynomal (string) given gauss code
!       For first call in a program, set setup=.true.
!       Otherwise can leave empty
        subroutine homfly(glen,gcode,hlen,homf,setup)
        use fwlc_parms
        implicit none
        integer, intent(in) :: glen
        character(len=glen), intent(in) :: gcode
        logical, intent(in) :: setup
!f2py   integer intent(in), optional :: setup = 1
        integer, intent(out) :: hlen
        character(len=len_homfly_max), intent(out) :: homf
        integer :: hfcode
        if (setup) then
          call setup_scoilhomfly(hfcode)
        endif
        homf = ''
        if(glen.lt.1) then
          homf = '1'
          hlen = 1
        else
          call compute_scoilhomfly( gcode, glen, homf, hlen)
          hlen = hlen-1
        endif
        end subroutine homfly
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: KMT
!       Run KMT reduction algorithm on a chain configuration
        subroutine kmt(n,r,nkmt,rkmt)
        use fwlc_parms
        use forfun, only : randi, segment_intersect_triangle
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        integer, intent(out) :: nkmt
        real(dbl), intent(out) :: rkmt(3,n)
        real(dbl) :: p1(3),p2(3),p3(3),p4(3),p5(3)
        integer ::  i, bead, oops, iter
        logical :: remove
        nkmt = n
        rkmt = r
        oops = 0
        do iter = 1,10*n
          ! pick a random bead
          bead = randi(2,nkmt-1)
          p1 = rkmt(:,bead-1)
          p2 = rkmt(:,bead)
          p3 = rkmt(:,bead+1)
          ! try to remove it
          remove = .true.
          do i = 1,nkmt
            if (i.ge.bead-2.and.i.le.bead+1) cycle
            p4 = rkmt(:,i)
            p5 = rkmt(:,i+1)
            if (segment_intersect_triangle(p1,p2,p3,p4,p5).eq.1) then
              ! can't remove this bead !
              remove = .false.
              oops = oops + 1
              exit
            endif
          enddo
          if (remove) then ! remove bead
            rkmt(:,bead:nkmt-1) = rkmt(:,bead+1:nkmt)
            rkmt(:,nkmt) = 0
            nkmt = nkmt-1
          endif
          if (nkmt.le.4.or.oops.gt.10) exit
        enddo
        end subroutine kmt
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: REDUCE_CROSSINGS
!       Returns crossing information for a chain that has been simplified
!       NOTE: The knot-type inferred from the crossing information will be the
!       same as the original chain, but writhe for example will be different
        !  replace variables nx, xdat with ncr, crdat to avoid possible conflict of variable names
        subroutine reduce_crossings(n,r,nx_red,xdat_red)
        use fwlc_parms
        implicit none
        integer, intent(in) :: n
        real(dbl), intent(in) :: r(3,n)
        integer, intent(out) :: nx_red
        real(dbl), intent(out) :: xdat_red(4,n*n)
        real(dbl) :: rcp(3,n), rkmt(3,n), rmat(3,3), theta, phi
        real(dbl) :: ct, st, cp, sp, crdat(4,n*n), rnd
        integer :: ntry, i, ncr, goal, nkmt
        call kmt(n,r,nkmt,rkmt) ! reduce number of beads from n to nkmt
        call find_crossings(nkmt,rkmt(:,1:nkmt),nx_red,xdat_red)
        goal = 20 ! goal is to get fewer than 20 crossings
        if (nx_red.le.goal) return
        ! otherwise, try some different projections
        ntry = 25 ! number of different projections to try
        do i = 1,ntry
          rcp = rkmt
          call random_number(rnd)
          phi = rnd*twopi
          call random_number(rnd)
          theta = acos(2._dbl*rnd-1._dbl)
          ct = cos(theta)
          st = sin(theta)
          cp = cos(phi)
          sp = sin(phi)
          rmat(1,1) = cp*ct
          rmat(2,1) = sp
          rmat(3,1) = -cp*st
          rmat(1,2) = -ct*sp
          rmat(2,2) = cp
          rmat(3,2) = sp*st
          rmat(1,3) = st
          rmat(2,3) = 0._dbl
          rmat(3,3) = ct
          rcp(:,1:nkmt) = matmul(rmat,rcp(:,1:nkmt))
          call find_crossings(nkmt,rcp(:,1:nkmt),ncr,crdat)
          if (ncr.lt.nx_red) then
            nx_red = ncr
            xdat_red = crdat
            if (nx_red.lt.goal) return
          endif
        enddo
        endsubroutine reduce_crossings
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: CRANKSHAFT
!       Perform a crankshaft trial move
        subroutine crankshaft(n,r,pta,ptb,angle)
        use fwlc_parms
        use forfun, only : rotmat
        implicit none
        integer, intent(in) :: n, pta, ptb
        real(dbl), intent(in) :: angle
        real(dbl), intent(inout) :: r(3,n)
        integer :: i
        real(dbl) :: axis(3), vec(3), rot(3,3)
        axis = r(:,ptb) - r(:,pta) ! axis of rotation
        rot = rotmat(axis,angle)   ! rotation matrix
        vec = r(:,pta) !
        if (pta.lt.ptb) then
          do i = pta+1,ptb-1
            r(:,i) = matmul(rot,r(:,i)-vec)+vec
          enddo
        else
          do i = pta+1,n
            r(:,i) = matmul(rot,r(:,i)-vec)+vec
          enddo
          do i = 1,ptb-1
            r(:,i) = matmul(rot,r(:,i)-vec)+vec
          enddo
        endif
        end subroutine crankshaft
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: DISPLACE
!       Perform a displacement trial move
        subroutine displace(n,r,pta,ptb,dist)
        use fwlc_parms
        use forfun, only : randvec
        implicit none
        integer, intent(in) :: n, pta, ptb
        real(dbl), intent(in) :: dist
        real(dbl), intent(inout) :: r(3,n)
        integer :: i
        real(dbl) :: vec(3) ! displacement vector
        vec = dist*randvec()
        if (pta.lt.ptb) then
          do i = pta+1,ptb-1
            r(:,i) = r(:,i)+vec
          enddo
        else
          do i = pta+1,n
            r(:,i) = r(:,i)+vec
          enddo
          do i = 1,ptb-1
            r(:,i) = r(:,i)+vec
          enddo
        endif
        end subroutine displace
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: REPTATION
!       Perform a reptation trial move
!
!        Old reptation move, adapted (comments 'NEW') & commented
!       Using subroutines syst, rot, rot2, rot3 below
!
        subroutine reptation(nseg,r,is,il,ierr)
        use fwlc_parms
        implicit none
        integer, intent(in) :: nseg, is, il
        integer, intent(out):: ierr
        real(dbl), intent(inout) :: r(3,nseg)          ! points; note: i=1,...,N; cp. xyz below

        ! Old reptation move:
        ! subroutine REPT(nseg,xyz,is,il,ierr)
        ! implicit none
        ! integer, intent(IN) :: nseg,is,il            ! is = start of 3-seg section (s="short")
                                                       ! il = start of 4-seg section (l="long")
        ! integer, intent(OUT):: ierr

        real(dbl) :: xyz(3,nseg+1)                     ! points; note: i=1,...,N+1
        real(dbl) :: uvw(3,nseg),h(3)
        real(dbl) :: uvwmag(nseg)                      ! NEW: save segment lengths
        real(dbl) :: xl,yl,zl,rl2,xs,ys,zs,rs2,rl,rs,dtsc
        real(dbl) :: dts,dtet,x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4
        real(dbl) :: sx,sy,sz,r2new,tet,fi1,fi2,ex,ey,ez
        real(dbl) :: dcx,dcy,dcz,dce,ax,ay,az,a,bx,by,bz,b
        real(dbl) :: c0,s0,teta,c,c1,s,a11,a12,a13,a21,a22,a23
        real(dbl) :: a31,a32,a33,dx1,dx2,dx3,dx4,dy1,dy2,dy3,dy4
        real(dbl) :: dz1,dz2,dz3,dz4,xs1,xs2,xs3,ys1,ys2,ys3
        real(dbl) :: zs1,zs2,zs3,xt,yt,zt,exy,exz,eyz
        real(dbl) :: exv(3),eyv(3),ezv(3)
        real(dbl) :: dx(nseg),dy(nseg),dz(nseg)
        real(dbl) :: x(nseg+1),y(nseg+1),z(nseg+1)
        integer :: i,j,i1,i2,il2,il3,il4,il5,is2,is3,is4,jm

        ierr=0

        do i=1, nseg              ! NEW: map points r to xyz
           xyz(:,i) = r(:,i)
        enddo
        xyz(:,nseg+1) = xyz(:,1)

        uvw = xyz(:,2:nseg+1) - xyz(:,1:nseg)    ! uvw(i) = xyz(i+1) - xyz(i), i=1,...,nseg
                                                 ! segment vectors
        do i=1, nseg
           uvwmag(i) = sqrt(sum(uvw(:,i)**2))    ! save lengths of segment vectors
        enddo                                    ! END NEW

        x = xyz(1,:)    ! r(i) = points, i=1,...,N+1
        y = xyz(2,:)    ! r = (x,y,z)
        z = xyz(3,:)

        dx = x(2:nseg+1)-x(1:nseg)     ! dr(i) = r(i+1) - r(i), i=1,...,nseg
        dy = y(2:nseg+1)-y(1:nseg)     ! segment vectors
        dz = z(2:nseg+1)-z(1:nseg)

        il2=il+1                       ! ilm = il + (m-1), m=2,3,4,5
        if(il2.gt.nseg) il2=il2-nseg   ! passing N=1
        il3=il+2
        if(il3.gt.nseg) il3=il3-nseg
        il4=il+3
        if(il4.gt.nseg) il4=il4-nseg
        il5=il+4
        if(il5.gt.nseg) il5=il5-nseg
        xl=x(il5)-x(il)                ! rl_v = displacement vector r(il+4) - r(il)
        yl=y(il5)-y(il)                ! of 4-seg section
        zl=z(il5)-z(il)
        rl2=xl*xl+yl*yl+zl*zl          ! rl2 = magnitude squared of rl_v
        if(rl2.gt.9._dbl) then         ! error out if length of rl > 3:
          ierr=1                       ! 4-seg section can only be replaced by 3-seg section
          return                       ! if rl < 3
        endif

        is2=is+1                       ! ism = is + (m-1), m=2,3,4
        if(is2.gt.nseg) is2=is2-nseg   ! passing N=1
        is3=is+2
        if(is3.gt.nseg) is3=is3-nseg
        is4=is+3
        if(is4.gt.nseg) is4=is4-nseg
        xs=x(is4)-x(is)                ! rs_v = displacement vector r(is+3) - r(is)
        ys=y(is4)-y(is)                ! of 3-seg section
        zs=z(is4)-z(is)
        rs2=xs*xs+ys*ys+zs*zs          ! rs2 = magnitude squared of rs_v

        rl=sqrt(rl2)                   ! rl = length of rl_v
        rs=sqrt(rs2)                   ! rs = length of rs_v
        dtsc=rl-rs                     ! dtsc = rl-rs = constant
        dts=-dtsc                      ! adjust theta by increments dts
        dtet=dts                       ! dtet = rotation angle theta to modify 4-seg section


        ! iterative process to adjust theta in 4-seg section by increments dts so that rl_new = rs
 111    dts=dts / 2._dbl                    ! nested intervals
        if(dabs(dts).lt.1.D-12) goto 112    ! increment dts converged to 0 => finished
        ! rm = 4 displacement vectors of 4-seg section, m=1,2,3,4
        x1=dx(il)        ! r1 = dr(il)
        y1=dy(il)
        z1=dz(il)
        x2=dx(il2)       ! r2 = dr(il+1)
        y2=dy(il2)
        z2=dz(il2)
        x3=dx(il3)       ! r3 = dr(il+2)
        y3=dy(il3)
        z3=dz(il3)
        x4=dx(il4)       ! r4 = dr(il+3)
        y4=dy(il4)
        z4=dz(il4)

        call syst(-x2,-y2,-z2,-x1,-y1,-z1,exv,eyv,ezv)   ! find ez perp r1, r2
        call rot(x1,y1,z1,dtet,exv,eyv,ezv)              ! rotation of r1 by angle dtet about ez: change theta_1
                                                         ! => dihedral angle (r1,r2,r3) conserved

        call syst(-x3,-y3,-z3,-x2,-y2,-z2,exv,eyv,ezv)   ! find ez perp r2, r3
        xt=x1+x2                                         ! rt = r1 + r2
        yt=y1+y2
        zt=z1+z2
        call rot(x2,y2,z2,dtet,exv,eyv,ezv)              ! rotation of r2 by angle dtet about ez: change theta_2
                                                         ! => dihedral angle (r2,r3,r4) conserved

        call rot(xt,yt,zt,dtet,exv,eyv,ezv)              ! rotation of rt by angle dtet about ez
                                                         ! => dihedral angle (r1,r2,r3) also conserved
                                                         ! and theta_1 conserved

        call syst(x3,y3,z3,x4,y4,z4,exv,eyv,ezv)         ! find ez perp r3, r4
        call rot(x4,y4,z4,dtet,exv,eyv,ezv)              ! rotation of r4 by angle dtet about ez: change theta_3
                                                         ! => dihedral angle (r2,r3,r4) conserved

        sx=xt+x3+x4                 ! s = rl_v_new = new displacement vector of 4-seg section
        sy=yt+y3+y4                 ! modifying r(il+4) - r(il)
        sz=zt+z3+z4
        r2new=sx*sx+sy*sy+sz*sz     ! magnitude squared of new displacement vector, modifying rl2

        if(dts.gt.0._dbl) then      ! dts>0: rl < rs
          if(r2new.gt.rs2) then     ! if rl2_new > rs2: reduce theta
            dtet=dtet-dts
          else                      ! if rl2_new < rs2: increase theta
            dtet=dtet+dts
          endif
          goto 111
        else                        ! dts<0: rl > rs
          if(r2new.gt.rs2) then     ! if rl2_new > rs2: reduce theta
            dtet=dtet+dts
          else
            dtet=dtet-dts           ! if rl2_new < rs2: increase theta
          endif
          goto 111                  ! next iteration until dts converged to 0
        endif
        ! end iterative process to adjust theta

 112    if(dabs(r2new-rs2).gt.1.D-7) then  ! if rl_new not adjusted to rs: error out
          ierr=2
          return
        endif
        x1=xt-x2
        y1=yt-y2
        z1=zt-z2
        call rot2(xs,ys,zs,sx,sy,sz,tet,fi1,fi2)  ! find tet, fi1, fi2 for rot rs_v -> rl_v_new
        call rot3(x1,y1,z1,tet,fi1,fi2)           ! rotate segment vectors of 4-seg section onto
        call rot3(x2,y2,z2,tet,fi1,fi2)           ! net displacement rs_v
        call rot3(x3,y3,z3,tet,fi1,fi2)
        call rot3(x4,y4,z4,tet,fi1,fi2)

        ! find angle teta between center of masses of 3-seg and new 4-seg section
        ex=xs/rs                             ! unit vector of rs_v =: rs_unit
        ey=ys/rs
        ez=zs/rs
        dcx=(x(is2)+x(is3))*0.5_dbl - x(is)  ! cm of intermediate points 2, 3 in 3-seg section
        dcy=(y(is2)+y(is3))*0.5_dbl - y(is)  ! relative to x(is)
        dcz=(z(is2)+z(is3))*0.5_dbl - z(is)
        dce=dcx*ex+dcy*ey+dcz*ez             ! projection of cm on rs_v
        ax=dcx-ex*dce                        ! a_v = comp of cm perp to rs_unit
        ay=dcy-ey*dce
        az=dcz-ez*dce
        a=ax*ax+ay*ay+az*az                  ! a = magnitude squared of a_v

        dcx=(3._dbl*x1 + 2._dbl*x2 + x3)/3._dbl  ! cm of intermediate points 2, 3, 4 in new 4-seg section
        dcy=(3._dbl*y1 + 2._dbl*y2 + y3)/3._dbl  ! relative to x(il):
        dcz=(3._dbl*z1 + 2._dbl*z2 + z3)/3._dbl  ! cm = 1/3 (x2+x3+x4) = 1/3 (r1 + r1+r2 + r1+r2+r3)
        dce=dcx*ex+dcy*ey+dcz*ez                 ! projection of cm on rs_v = rl_v_new
        bx=dcx-ex*dce                            ! b_v = comp of cm perp to rs_unit
        by=dcy-ey*dce
        bz=dcz-ez*dce
        b=bx*bx+by*by+bz*bz                  ! b = magnitude squared of b_v

        c0=(ax*bx+ay*by+az*bz)/sqrt(a*b)     ! cos(teta) where teta = angle bw a_v, b_v
        sx=ay*bz-az*by                       ! s_v = a_v x b_v = a b sin(teta) rs_unit
        sy=az*bx-ax*bz
        sz=ax*by-ay*bx
        s0=ex*sx+ey*sy+ez*sz                 ! s0 = a b sin(teta)
        if(c0.gt.1._dbl) then
          teta=0._dbl
        elseif(c0.lt.-1._dbl) then
          teta=pi
        else
          teta=-acos(c0)
          if(s0.lt.0._dbl) teta=-teta
        endif
        ! end find angle teta

        c=cos(teta)
        c1=1._dbl - c
        s=sin(teta)
        exy=ex*ey
        exz=ex*ez
        eyz=ey*ez
        a11=c+ex*ex*c1     ! A = a_ij = rotation matrix for rot by angle teta about rs_unit
        a12=exy*c1-s*ez    ! see wikipedia rotation matrix from axis and angle
        a13=exz*c1+s*ey
        a21=exy*c1+s*ez
        a22=c+ey*ey*c1
        a23=eyz*c1-s*ex
        a31=exz*c1-s*ey
        a32=eyz*c1+s*ex
        a33=c+ez*ez*c1

        dx1=a11*x1+a12*y1+a13*z1  ! rotate segment vectors of new 4-seg section about rs_unit
        dy1=a21*x1+a22*y1+a23*z1  ! to align cm of 4-seg section with cm of 3-seg section
        dz1=a31*x1+a32*y1+a33*z1

        dx2=a11*x2+a12*y2+a13*z2
        dy2=a21*x2+a22*y2+a23*z2
        dz2=a31*x2+a32*y2+a33*z2

        dx3=a11*x3+a12*y3+a13*z3
        dy3=a21*x3+a22*y3+a23*z3
        dz3=a31*x3+a32*y3+a33*z3

        dx4=xs-dx1-dx2-dx3        ! segment vector r4 = rs_v - r1 - r2 - r3
        dy4=ys-dy1-dy2-dy3
        dz4=zs-dz1-dz2-dz3

        ! result so far: 4-seg section is adjusted and rotated to fit in 3-seg section
        ! now: adjust and rotate 3-seg section to fit in 4-seg section


        dts=dtsc       ! instead of dts = -dtsc = -(rl-rs) above
        dtet=dts       ! now: dtet = rotation angle theta to modify 3-seg section

        ! iterative process to adjust theta in 3-seg section by increments dts so that rs_new = rl
 11     dts=dts / 2._dbl
        if(dabs(dts).lt.1.D-12) goto 12
        xs1=dx(is)     ! rs1 = dr(is)
        ys1=dy(is)
        zs1=dz(is)
        xs2=dx(is2)    ! rs2 = dr(is+1)
        ys2=dy(is2)
        zs2=dz(is2)
        xs3=dx(is3)    ! rs3 = dr(is+2)
        ys3=dy(is3)
        zs3=dz(is3)

        call syst(-xs2,-ys2,-zs2,-xs1,-ys1,-zs1,exv,eyv,ezv)   ! find ez perp rs1, rs2
        call rot(xs1,ys1,zs1,dtet,exv,eyv,ezv)                 ! rotation of rs1 by angle dtet about ez: change theta_1
                                                               ! => dihedral angle (rs1,rs2,rs3) conserved
        call syst(xs2,ys2,zs2,xs3,ys3,zs3,exv,eyv,ezv)         ! find ez perp rs2, rs3
        call rot(xs3,ys3,zs3,dtet,exv,eyv,ezv)                 ! rotation of rs3 by angle dtet about ez: change theta_2
                                                               ! => dihedral angle (rs1,rs2,rs3) conserved

        sx=xs1+xs2+xs3               ! s = rs_v_new = new displacement vector of 3-seg section
        sy=ys1+ys2+ys3
        sz=zs1+zs2+zs3
        r2new=sx*sx+sy*sy+sz*sz      ! magnitude squared of new displacement vector, modifying rs2

        if(dts.gt.0._dbl) then       ! as for 4-seg section
          if(r2new.gt.rl2) then
            dtet=dtet-dts
          else
            dtet=dtet+dts
          endif
          goto 11
        else
          if(r2new.gt.rl2) then
            dtet=dtet+dts
          else
            dtet=dtet-dts
          endif
          goto 11
        endif
        ! end iterative process to adjust theta
        
 12     continue
        if(dabs(r2new-rl2).gt.1.D-7) then          ! if rs_new not adjusted to rl: error out
          ierr=3
          return
        endif
        call rot2(xl,yl,zl,sx,sy,sz,tet,fi1,fi2)   ! find tet, fi1, fi2 for rot rl_v -> rs_v_new
        call rot3(xs1,ys1,zs1,tet,fi1,fi2)         ! rotate segment vectors of 3-seg section onto
        call rot3(xs2,ys2,zs2,tet,fi1,fi2)         ! net displacement rl_v
        call rot3(xs3,ys3,zs3,tet,fi1,fi2)

        ! find angle teta between center of masses of 4-seg and new 3-seg section
        ex=xl/rl                                   ! unit vector of rl_v =: rl_unit
        ey=yl/rl
        ez=zl/rl
        dcx=(x(il2)+x(il3)+x(il4))/3._dbl - x(il)  ! cm of intermediate points 2, 3, 4  in 4-seg section
        dcy=(y(il2)+y(il3)+y(il4))/3._dbl - y(il)  ! relative to x(il)
        dcz=(z(il2)+z(il3)+z(il4))/3._dbl - z(il)
        dce=dcx*ex+dcy*ey+dcz*ez
        ax=dcx-ex*dce                              ! a_v = comp of cm perp to rv_unit
        ay=dcy-ey*dce
        az=dcz-ez*dce
        a=ax*ax+ay*ay+az*az

        dcx=(2._dbl*xs1 + xs2) * 0.5_dbl           ! cm of intermediate points 2, 3 in new 3-seg section
        dcy=(2._dbl*ys1 + ys2) * 0.5_dbl
        dcz=(2._dbl*zs1 + zs2) * 0.5_dbl
        dce=dcx*ex+dcy*ey+dcz*ez
        bx=dcx-ex*dce                          ! b_v = comp of cm perp to rl_unit
        by=dcy-ey*dce
        bz=dcz-ez*dce
        b=bx*bx+by*by+bz*bz

        c0=(ax*bx+ay*by+az*bz)/sqrt(a*b)       ! as for 4-seg section
        sx=ay*bz-az*by
        sy=az*bx-ax*bz
        sz=ax*by-ay*bx
        s0=ex*sx+ey*sy+ez*sz
        if(c0.gt.1._dbl) then
          teta=0._dbl
        elseif(c0.lt.-1._dbl) then
          teta=pi
        else
          teta=-acos(c0)
          if(s0.lt.0._dbl) teta=-teta
        endif
        ! end find angle teta

        c=cos(teta)                ! as for 4-seg section
        c1=1._dbl - c
        s=sin(teta)
        exy=ex*ey
        exz=ex*ez
        eyz=ey*ez
        a11=c+ex*ex*c1
        a12=exy*c1-s*ez
        a13=exz*c1+s*ey
        a21=exy*c1+s*ez
        a22=c+ey*ey*c1
        a23=eyz*c1-s*ex
        a31=exz*c1-s*ey
        a32=eyz*c1+s*ex
        a33=c+ez*ez*c1

        dx(il2)=a11*xs1+a12*ys1+a13*zs1  ! rotate segment vectors of new 3-seg section about rv_unit
        dy(il2)=a21*xs1+a22*ys1+a23*zs1  ! to align cm of 3-seg section with cm of 4-seg section;
        dz(il2)=a31*xs1+a32*ys1+a33*zs1  ! insert new 3-seg section in old 4-seg section

        dx(il3)=a11*xs2+a12*ys2+a13*zs2
        dy(il3)=a21*xs2+a22*ys2+a23*zs2
        dz(il3)=a31*xs2+a32*ys2+a33*zs2

        dx(il4)=xl-dx(il2)-dx(il3)
        dy(il4)=yl-dy(il2)-dy(il3)
        dz(il4)=zl-dz(il2)-dz(il3)

        i1=il                    ! rename segment indices between new and old 3-seg sections
        i2=i1-1
 123    if(i2.eq.0) i2=nseg
        dx(i1)=dx(i2)
        dy(i1)=dy(i2)
        dz(i1)=dz(i2)

        i1=i2                    ! i1 = i1-1
        i2=i2-1                  ! i2 = i2-1
        if(i1.ne.is4) goto 123   ! if last segment before old 3-seg section renamed: continue below

        dx(is)=dx1               ! insert new 4-seg section in old 3-seg section
        dy(is)=dy1
        dz(is)=dz1
        dx(is2)=dx2
        dy(is2)=dy2
        dz(is2)=dz2
        dx(is3)=dx3
        dy(is3)=dy3
        dz(is3)=dz3
        dx(is4)=dx4
        dy(is4)=dy4
        dz(is4)=dz4

        i1=is+1                  ! rename point indices
        i2=is
        jm=nseg+1
  124   x(i1)=x(i2)+dx(i2)
        y(i1)=y(i2)+dy(i2)
        z(i1)=z(i2)+dz(i2)
        if(i1.eq.jm) then
          x(1)=x(jm)
          y(1)=y(jm)
          z(1)=z(jm)
          i1=1
        endif
        if(i1.ne.il4) then
          i2=i1
          i1=i1+1
          goto 124
        endif

        !mmd=9
        !md(1)=is-1
        !if(md(1).eq.0) md(1)=jr1
        !md(2)=is
        !md(3)=is2
        !md(4)=is3
        !md(5)=is4
        !md(6)=il
        !md(7)=il2
        !md(8)=il3
        !md(8)=il3
        !md(9)=il4

        xyz(1,:) = x                                  ! new points
        xyz(2,:) = y
        xyz(3,:) = z
        xyz(:,nseg+1) = xyz(:,1)
        uvw = xyz(:,2:nseg+1) - xyz(:,1:nseg)         ! uvw(i) = xyz(i+1) - xyz(i), i=1,...,nseg
                                                      ! = new segment vectors
        ! Renormalize all segment vectors
        do i=1,nseg
          uvw(:,i) = uvwmag(i) * uvw(:,i)/sqrt(sum(uvw(:,i)**2))  ! normalize all uvw(i) using saved lengths
        enddo
        do i=1,nseg
          xyz(:,i+1) = xyz(:,i) + uvw(:,i)            ! define new points using normalized vectors
        enddo

        h = xyz(:,nseg+1) - xyz(:,1)                  ! displacement vector between beginning and end points 1, N+1
        if ( sum(h**2).gt.1D-15 ) then                ! if not zero:
          do i=1,nseg
            uvw(:,i) = uvw(:,i) - h/nseg              ! adjust segment vectors
          enddo
          do i=1,nseg
            xyz(:,i+1) = xyz(:,i) + uvw(:,i)          ! adjust points
          enddo
        endif

        do i=1, nseg              ! NEW: map xyz to r
           r(:,i) = xyz(:,i)
        enddo                     ! END NEW
        return
      end subroutine reptation
      
!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: SYST
!        Old reptation subroutine, adapted (comments 'NEW') & commented
!       Determination of coordinate system connected with r1 and r2
        subroutine syst(x1,y1,z1,x2,y2,z2,exv,eyv,ezv)
        use fwlc_parms
        implicit none

        real(dbl), intent(in) :: x1,y1,z1,x2,y2,z2
        real(dbl), intent(out) :: exv(3),eyv(3),ezv(3)
        real(dbl) :: rnor

        exv(1)=-x1     ! ex = -r1
        exv(2)=-y1
        exv(3)=-z1
        rnor=sqrt(exv(1)*exv(1)+exv(2)*exv(2)+exv(3)*exv(3))  ! NEW
        exv(1)=exv(1)/rnor            ! normalize ex to unity
        exv(2)=exv(2)/rnor
        exv(3)=exv(3)/rnor            ! END NEW

        ezv(1)=exv(2)*z2-exv(3)*y2    ! ez = ex x r2
        ezv(2)=exv(3)*x2-exv(1)*z2
        ezv(3)=exv(1)*y2-exv(2)*x2
        rnor=sqrt(ezv(1)*ezv(1)+ezv(2)*ezv(2)+ezv(3)*ezv(3))
        ezv(1)=ezv(1)/rnor            ! normalize ez to unity
        ezv(2)=ezv(2)/rnor
        ezv(3)=ezv(3)/rnor

        eyv(1)=ezv(2)*exv(3)-ezv(3)*exv(2)  ! ey = ez x ex
        eyv(2)=ezv(3)*exv(1)-ezv(1)*exv(3)
        eyv(3)=ezv(1)*exv(2)-ezv(2)*exv(1)

        return
        end subroutine syst

!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: ROT
!        Old reptation subroutine, adapted & commented
!       Rotation of r=(x,y,z) by angle dtet about ezv
        subroutine rot(x,y,z,dtet,exv,eyv,ezv)
        use fwlc_parms
        implicit none

        real(dbl), intent(inout) :: x,y,z
        real(dbl), intent(in) :: dtet,exv(3),eyv(3),ezv(3)
        real(dbl) :: xi,yi,zi,co,si,xin,yin

        xi=exv(1)*x+exv(2)*y+exv(3)*z      ! find components of r in exv,eyv,ezv
        yi=eyv(1)*x+eyv(2)*y+eyv(3)*z
        zi=ezv(1)*x+ezv(2)*y+ezv(3)*z
        co=cos(dtet)
        si=sin(dtet)
        xin=co*xi-si*yi                    ! rotate x, y components
        yin=si*xi+co*yi
        x=exv(1)*xin+eyv(1)*yin+ezv(1)*zi  ! find rotated vector
        y=exv(2)*xin+eyv(2)*yin+ezv(2)*zi
        z=exv(3)*xin+eyv(3)*yin+ezv(3)*zi
        return
        end subroutine rot

!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: ROT2
!        Old reptation subroutine, adapted (comments 'NEW') & commented
!       find angles tet = Delta theta, fi1, fi2
!       tet = Delta theta for 1 onto 2
        subroutine rot2(x1,y1,z1,x2,y2,z2,tet,fi1,fi2)
        use fwlc_parms
        implicit none

        real(dbl),intent(in) :: x1,y1,z1,x2,y2,z2
        real(dbl),intent(out) :: fi1,fi2,tet

        real(dbl) :: tet1,tet2,rxy1,rxy2,aa
        real(dbl) :: r1, r2            ! NEW: vectors have different lengths

        rxy1=x1*x1+y1*y1
        r1=sqrt(rxy1+z1*z1)            ! NEW: r1 = sqrt(x1*x1 + y1*y1 + z1*z1) = |r1|
        rxy1=sqrt(rxy1)

        rxy2=x2*x2+y2*y2
        r2=sqrt(rxy2+z2*z2)            ! NEW: r2 = sqrt(x2*x2 + y2*y2 + z2*z2) = |r2|
        rxy2=sqrt(rxy2)

        aa=z1/r1                       ! NEW
        if(aa.gt.1._dbl) aa=1._dbl     ! should never happen
        if(aa.lt.-1._dbl) aa=-1._dbl   ! should never happen
        tet1=asin(aa)                  ! tet1 = angle bw r1 and global xy-plane

        aa=z2/r2
        if(aa.gt.1._dbl) aa=1._dbl
        if(aa.lt.-1._dbl) aa=-1._dbl
        tet2=asin(aa)                  ! tet2 = angle bw r2 and global xy-plane

        tet=tet2-tet1                  ! tet = tet2 - tet1 = 1 onto 2
        fi1=atan2(y1/rxy1,x1/rxy1)     ! fi1 = azimuthal angle of r1 in global cs
        fi2=atan2(y2/rxy2,x2/rxy2)     ! f12 = azimuthal angle of r2 in global cs
        return
        end subroutine rot2

!}}}
!------------------------------------------------------------------------------
!{{{    SUBROUTINE: ROT3
!        Old reptation subroutine, adapted & commented
!       rotation of r2 onto r1
!       in : r2 = (x,y,z)
!       out: r1
        subroutine rot3(x,y,z,tet,fi1,fi2)
        use fwlc_parms
        implicit none

        real(dbl),intent(in) :: tet,fi1,fi2
        real(dbl),intent(inout) :: x,y,z
        real(dbl) :: si,co,xi,yi,xii

        si=sin(-fi2)  ! rotate r2 about z-axis back by -fi2 onto xz-plane
        co=cos(-fi2)  ! => r2'
        xi=x*co-y*si
        yi=x*si+y*co

        si=sin(tet)   ! rotate r2' about y-axis back by -tet => r2"
        co=cos(tet)
        xii=xi*co+z*si
        z=-xi*si+z*co

        si=sin(fi1)   ! rotate r2" about z-axis by fi1 onto r1
        co=cos(fi1)
        x=xii*co-yi*si
        y=xii*si+yi*co
        return
        end subroutine rot3
!}}}
!------------------------------------------------------------------------------

      end module fwlc
!}}}
