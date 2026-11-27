      module hmixing
!     Contains subroutines that add horizontal mixing to ru/rv

#include "cppdefs.opt"

      use dimensions
      use diagnostics
      use ocean_vars
      use grid
      use mixing
      use scalars

      implicit none

      private

      real,dimension(:,:),allocatable :: UFx,UFy,VFx,VFy

      public uv_visc3d
#if defined NHMG && defined W_VIS2
      public w_visc3d
#endif

      contains
!------------------------------------------------------------------
      subroutine init_hmixing
      ! allocate work space for the stress components

      allocate( UFx(GLOBAL_2D_ARRAY) ); UFx=0.
      allocate( UFy(GLOBAL_2D_ARRAY) ); UFy=0.
      allocate( VFx(GLOBAL_2D_ARRAY) ); VFx=0.
      allocate( VFy(GLOBAL_2D_ARRAY) ); VFy=0.

      end subroutine init_hmixing
!------------------------------------------------------------------
      subroutine uv_visc3d(ru,rv,k)

! Compute harmonic mixing of momentum, along constant S-surfaces as
! horizontal divergence of the stress tensor. A transverse isotropy is
! assumed so the stress tensor is splitted into vertical and horizontal
! subtensors.
!
! Reference: Wajsowicz, R. C., 1993: A consistent formulation of
!            the anisotropic stress tensor for use in models of
!            the large-scale ocean circulation, JCP, 105, 333-338.
!
! Stresses evaluated at n+1/2 (nrhs). Called from step3d_uv1 only
! The flux divergence is accumulated into ru,rv in area-integrated
! units [m4/s2]; the barotropic mode receives the vertical integral
! through the rufrc = sum_k ru assembly in step3d_uv1.

      ! Import/export
      integer, intent(in) :: k
      real,dimension(GLOBAL_2D_ARRAY,nz) :: ru,rv
      ! Local
      integer i,j
      real cff

      if (.not.allocated(UFx)) call init_hmixing

!  Compute flux-components of the horizontal divergence of the stress
!  tensor (m5/s2) in XI- and ETA-directions.

      do j=0,ny
        do i=0,nx
          cff=0.5*Hz(i,j,k)*visc2_r(i,j)*(

     &    dn_r(i,j)*pm(i,j)*( (pn(i  ,j)+pn(i+1,j))*u(i+1,j,k,nrhs)
     &                       -(pn(i-1,j)+pn(i  ,j))*u(i  ,j,k,nrhs)
     &                                                            )

     &   -dm_r(i,j)*pn(i,j)*( (pm(i,j  )+pm(i,j+1))*v(i,j+1,k,nrhs)
     &                       -(pm(i,j-1)+pm(i,j  ))*v(i,j  ,k,nrhs)
     &                                                           ))
          UFx(i,j)=  cff*dn_r(i,j)*dn_r(i,j)
          VFy(i,j)= -cff*dm_r(i,j)*dm_r(i,j)
        enddo
      enddo
      do j=1,ny+1
        do i=1,nx+1
          cff=0.125*(Hz(i-1,j,k)+Hz(i,j,k)+Hz(i-1,j-1,k)
     &                       +Hz(i,j-1,k))*visc2_p(i,j)*(

     &    0.25*(pm(i-1,j)+pm(i,j)+pm(i-1,j-1)+pm(i,j-1))*dn_p(i,j)
     &                   *( (pn(i  ,j-1)+pn(i  ,j))*v(i  ,j,k,nrhs)
     &                     -(pn(i-1,j-1)+pn(i-1,j))*v(i-1,j,k,nrhs)
     &                                                            )

     &   +0.25*(pn(i-1,j)+pn(i,j)+pn(i-1,j-1)+pn(i,j-1))*dm_p(i,j)
     &                   *( (pm(i-1,j  )+pm(i,j  ))*u(i,j  ,k,nrhs)
     &                     -(pm(i-1,j-1)+pm(i,j-1))*u(i,j-1,k,nrhs)
     &                                                           ))
     &                                                 *pmask(i,j)
          UFy(i,j)= cff*dm_p(i,j)*dm_p(i,j)
          VFx(i,j)= cff*dn_p(i,j)*dn_p(i,j)
        enddo
      enddo

! Add the flux divergence to ru,rv

      do j=1,ny
        do i=1,nx
          ru(i,j,k) = ru(i,j,k)
     &      + 0.5*( (pn(i-1,j)+pn(i,j))*(UFx(i,j)  -UFx(i-1,j))
     &             +(pm(i-1,j)+pm(i,j))*(UFy(i,j+1)-UFy(i,j)) )

          rv(i,j,k) = rv(i,j,k)
     &      + 0.5*( (pn(i,j-1)+pn(i,j))*(VFx(i+1,j)-VFx(i,j))
     &             +(pm(i,j-1)+pm(i,j))*(VFy(i,j)  -VFy(i,j-1)) )
        enddo
      enddo

      if (diag_uv) then
        do j=1,ny
          do i=1,nx
            Udiag(i,j,k,ihmix) = 0.5*dxdyi_u(i,j)*
     &              ( (pn(i-1,j)+pn(i,j))*(UFx(i,j)  -UFx(i-1,j))
     &               +(pm(i-1,j)+pm(i,j))*(UFy(i,j+1)-UFy(i,j)) )
            Vdiag(i,j,k,ihmix) = 0.5*dxdyi_v(i,j)*
     &              ( (pn(i,j-1)+pn(i,j))*(VFx(i+1,j)-VFx(i,j))
     &               +(pm(i,j-1)+pm(i,j))*(VFy(i,j)  -VFy(i,j-1)) )
          enddo
        enddo
      endif

      end subroutine uv_visc3d

#if defined NHMG && defined W_VIS2
!------------------------------------------------------------------
      subroutine w_visc3d(rw,k)

! Laplacian mixing of w along S-surfaces with visc2_r (background +
! sponge), same form as t3dmix_S. Added to rw [m4/s2] in step3d_uv1.

      ! Import/export
      integer, intent(in) :: k
      real,dimension(GLOBAL_2D_ARRAY,0:nz) :: rw
      ! Local
      integer i,j
      real hw0,hw1

      if (.not.allocated(UFx)) call init_hmixing

      ! UFx/VFy reused as x/y fluxes; Hzw = w-cell thickness
      do j=1,ny
        do i=1,nx+1
          if (k<nz) then
            hw0=0.5*(Hz(i-1,j,k)+Hz(i-1,j,k+1))
            hw1=0.5*(Hz(i  ,j,k)+Hz(i  ,j,k+1))
          else
            hw0=0.5*Hz(i-1,j,nz)
            hw1=0.5*Hz(i  ,j,nz)
          endif
          UFx(i,j)=0.25*(visc2_r(i,j)+visc2_r(i-1,j))
     &                 *pmon_u(i,j)*(hw0+hw1)
     &                 *(w(i,j,k,nrhs)-w(i-1,j,k,nrhs))*umask(i,j)
        enddo
      enddo
      do j=1,ny+1
        do i=1,nx
          if (k<nz) then
            hw0=0.5*(Hz(i,j-1,k)+Hz(i,j-1,k+1))
            hw1=0.5*(Hz(i,j  ,k)+Hz(i,j  ,k+1))
          else
            hw0=0.5*Hz(i,j-1,nz)
            hw1=0.5*Hz(i,j  ,nz)
          endif
          VFy(i,j)=0.25*(visc2_r(i,j)+visc2_r(i,j-1))
     &                 *pnom_v(i,j)*(hw0+hw1)
     &                 *(w(i,j,k,nrhs)-w(i,j-1,k,nrhs))*vmask(i,j)
        enddo
      enddo

      do j=1,ny
        do i=1,nx
          rw(i,j,k)=rw(i,j,k)+UFx(i+1,j)-UFx(i,j)
     &                       +VFy(i,j+1)-VFy(i,j)
        enddo
      enddo

      end subroutine w_visc3d
#endif

      end module hmixing
