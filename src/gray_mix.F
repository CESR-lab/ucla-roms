      module gray_mix

      ! Gray-zone boundary-layer mixing (law of the wall)
      ! -------------------------------------------------
      ! Near-boundary viscosity/diffusivity at w-points:
      !   A = vonKar u* d / (1+(d/h)^4),   h = max(hmin, z(n)-z(0))
      ! Bottom:  d = height above bed, u* from the model drag law.
      ! Surface: d = depth below surface, u* from the wind stress.
      ! Merged with the existing Akv/Akt as sqrt(A0^2+Ab^2+As^2),
      ! as lmd_kpp does for BKPP. A0 is the LMD interior (LMD_MIXING)
      ! or the initial Akv/Akt (Akv_bak or ANA_VMIX) otherwise.
      ! Concept: M. Ho (graybbl). Not for use with LMD_KPP/LMD_BKPP.
      ! User parameters in gray_mix.opt.

#include "cppdefs.opt"
#if defined GRAY_MIX && defined SOLVE3D
# if defined LMD_KPP || defined LMD_BKPP
#  error "GRAY_MIX cannot be combined with LMD_KPP or LMD_BKPP"
# endif

      use param
      use dimensions
      use scalars
      use grid
      use ocean_vars
      use mixing
      use surf_flux
      use roms_mpi

      implicit none

      private

#include "gray_mix.opt"

# ifndef LMD_MIXING
      real,allocatable,dimension(:,:,:) :: Akv0, Akt0  ! baseline A0
# endif
      logical :: init_gray_done = .false.

      public gray_vmix

      contains

!----------------------------------------------------------------------
      subroutine init_gray_mix  ![
      implicit none

# ifndef LMD_MIXING
      allocate( Akv0(GLOBAL_2D_ARRAY,0:nz) ) ; Akv0 = Akv
      allocate( Akt0(GLOBAL_2D_ARRAY,0:nz) ) ; Akt0 = Akt
# endif

      if (mynode==0) then
        write(*,'(1x,A,3L3)') 'gray_mix: bot, sfc, trc =',
     &                         gray_bot, gray_sfc, gray_trc
        write(*,'(1x,A,I3,F7.2,A,I3,F7.2)')
     &       'gray_mix: nb_bot,hmin_bot =', nb_bot, hmin_bot,
     &               '  nb_sfc,hmin_sfc =', nb_sfc, hmin_sfc
      endif

      init_gray_done = .true.

      end subroutine init_gray_mix  !]
!----------------------------------------------------------------------
      subroutine gray_vmix(tind)  ![
      ! Add law-of-the-wall Akv/Akt near the bottom and surface
      implicit none

      integer,intent(in) :: tind

      integer :: i,j,k,kb,ks
      real    :: ub, ustb, usts, hb, hs, d, Ab, As, A2

      if (.not.init_gray_done) call init_gray_mix

      kb = min(nb_bot,nz)
      ks = max(nz-nb_sfc,0)

      do j=1,ny
        do i=1,nx

          ustb = 0. ; hb = 1.
          if (gray_bot) then
            ub = sqrt( 0.333333333333*(
     &              u(i,j,1,tind)**2 +u(i+1,j,1,tind)**2
     &                       +u(i,j,1,tind)*u(i+1,j,1,tind)
     &             +v(i,j,1,tind)**2 +v(i,j+1,1,tind)**2
     &                       +v(i,j,1,tind)*v(i,j+1,1,tind) ) )
            ! u* consistent with compute_rd_bott_drag.h (u*^2 = rd*|u|)
# ifndef LINEAR_DRAG_ONLY
            if (Zob > 0.) then
              ustb = vonKar*ub/log(1.+0.5*Hz(i,j,1)/Zob)
            else
# endif
              ustb = sqrt( min(rdrg, 0.8*Hz(i,j,1)/dt)*ub )
# ifndef LINEAR_DRAG_ONLY
            endif
# endif
            hb = max(hmin_bot, z_w(i,j,kb)-z_w(i,j,0))
          endif

          usts = 0. ; hs = 1.
          if (gray_sfc) then
# ifdef BULK_FRC
            usts = sqrt( sqrt( sustr_r(i,j)**2 +svstr_r(i,j)**2 ))
# else
            usts = sqrt( sqrt( 0.333333333333*(
     &        sustr(i,j)**2 + sustr(i+1,j)**2 + sustr(i,j)*sustr(i+1,j)
     &       +svstr(i,j)**2 + svstr(i,j+1)**2 + svstr(i,j)*svstr(i,j+1)
     &                                                          )))
# endif
            hs = max(hmin_sfc, z_w(i,j,nz)-z_w(i,j,ks))
          endif

          do k=0,nz
# ifndef LMD_MIXING
            Akv(i,j,k) = Akv0(i,j,k)
            Akt(i,j,k) = Akt0(i,j,k)
# endif
            d  = z_w(i,j,k)-z_w(i,j,0)
            Ab = vonKar*ustb*d/(1.+(d/hb)**4)
            d  = z_w(i,j,nz)-z_w(i,j,k)
            As = vonKar*usts*d/(1.+(d/hs)**4)
            A2 = Ab*Ab + As*As
# ifdef MASKING
            A2 = A2*rmask(i,j)
# endif
            Akv(i,j,k) = sqrt( Akv(i,j,k)**2 + A2 )
            if (gray_trc) Akt(i,j,k) = sqrt( Akt(i,j,k)**2 + A2 )
          enddo

        enddo
      enddo

      call exchange_xxx(Akv,Akt)

      end subroutine gray_vmix  !]

#endif /* GRAY_MIX && SOLVE3D */

      end module gray_mix
