MODULE integration

 !
 ! Vertical integration
 ! Method from Nils Gustafsson, SMHI, 2007
 !

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 SAVE

      real(kind=jprb), allocatable    :: logp_full_in(:,:)
      real(kind=jprb), allocatable    :: logp_half_in(:,:)
      real(kind=jprb), allocatable    :: logp_full_out(:,:)
      real(kind=jprb), allocatable    :: logp_half_out(:,:)
      integer(kind=jpim), allocatable :: mlev_out(:,:)
      integer(kind=jpim), allocatable :: ilev_out(:,:,:)
      real(kind=jprb), allocatable    :: weights_out(:,:,:)

      logical              :: do_prep_vintgr = .TRUE.

!$omp threadprivate(logp_full_in,logp_half_in,logp_full_out)
!$omp threadprivate(logp_half_out,mlev_out,ilev_out,weights_out)
!$omp threadprivate(do_prep_vintgr)

 CONTAINS 

 ! ----------------------------------------------
 ! ----------------------------------------------
 ! ----------------------------------------------

 SUBROUTINE prep_vintgr(kdim1,nlev,nlevec,    &
                        af,bf,afec,bfec,      &
                        ps,psec)
!
! Nils Gustafsson, SMHI, 2007
! 
      implicit none
!
      integer(kind=jpim) kdim1,nlev,nlevec
      real(kind=jprb) af(nlev),bf(nlev),afec(nlevec),bfec(nlevec)
      real(kind=jprb) ps(kdim1),psec(kdim1)
!
!-------------------------------------------------------------------------------
!
      integer(kind=jpim) nlev_in(kdim1),nlev_out
      integer(kind=jpim) maxlev_ilev
!
      real(kind=jprb) ah(nlev+1),bh(nlev+1),ahec(nlevec+1),bhec(nlevec+1)
!
      integer(kind=jpim) jhor,jlev
!
!-------------------------------------------------------------------------------
!

      nlev_in(:)  = nlevec
      nlev_out    = nlev
      maxlev_ilev = nlevec
      ! Pau Escriba, AEMET, 2019: Make weights computation allow host model in p-levels
      ! This is done by taking only the input levels above the ground in each grid point
      do jhor=1,kdim1
         inner: do jlev=maxlev_ilev,1,-1
            if (afec(jlev)+bfec(jlev)*psec(jhor).lt.psec(jhor) ) then
               nlev_in(jhor)=jlev
               exit inner
            endif
         end do inner
      end do
!
      if ( .not. do_prep_vintgr ) call clear_vintgr
!
      allocate(logp_full_in(maxlev_ilev  ,kdim1))
      allocate(logp_half_in(maxlev_ilev+1,kdim1))
      allocate(logp_full_out(kdim1,nlev_out))
      allocate(logp_half_out(kdim1,nlev_out+1))
      allocate(mlev_out(kdim1,nlev_out))
      allocate(ilev_out(maxlev_ilev,kdim1,nlev_out))
      allocate(weights_out(maxlev_ilev,kdim1,nlev_out))
!
      ah(nlev_out+1) = 0._jprb
      bh(nlev_out+1) = 1._jprb

      do jlev=nlev_out,1,-1
         ah(jlev) = 2._jprb*af(jlev) - ah(jlev+1)
         bh(jlev) = 2._jprb*bf(jlev) - bh(jlev+1)
      end do
!
      ah(1) = af(1)/sqrt(2._jprb)
      bh(1) = 0._jprb
!
      do jhor=1,kdim1
         ahec(nlev_in(jhor)+1) = 0._jprb
         bhec(nlev_in(jhor)+1) = 1._jprb
         do jlev=nlev_in(jhor),2,-1
            ahec(jlev) = 0.5_jprb*(afec(jlev) + afec(jlev-1))
            bhec(jlev) = 0.5_jprb*(bfec(jlev) + bfec(jlev-1))
         end do
!
         ahec(1) = afec(1)/sqrt(2._jprb)
         bhec(1) = 0._jprb
!
         do jlev=1,nlev_in(jhor)+1
            logp_half_in(jlev,jhor) = log(ahec(jlev)+bhec(jlev)*psec(jhor) )
         end do
!
      end do
!
      do jlev=1,nlev_out
         do jhor=1,kdim1
            logp_full_out(jhor,jlev) = log(af(jlev)+bf(jlev)*ps(jhor)  )
         end do
      end do
!
      do jlev=1,nlev_out+1
         do jhor=1,kdim1
            logp_half_out(jhor,jlev) = log(ah(jlev)+bh(jlev)*ps(jhor) )
         end do
      end do
!
      do jhor=1,kdim1
         do jlev=1,nlev_in(jhor)
            logp_full_in(jlev,jhor) = log(afec(jlev)+bfec(jlev)*psec(jhor) )
         end do
      end do
!
      call integr_weights(kdim1,nlev_in,nlev_out,                      &
                                logp_full_in,logp_half_in,             &
                                logp_full_out,logp_half_out,           &
                                maxlev_ilev,                           &
                                mlev_out,ilev_out,weights_out)

      do_prep_vintgr = .FALSE.

END SUBROUTINE prep_vintgr
 ! ----------------------------------------------
 ! ----------------------------------------------
 ! ----------------------------------------------
SUBROUTINE clear_vintgr

 IMPLICIT NONE

      deallocate(logp_full_in)
      deallocate(logp_half_in)
      deallocate(logp_full_out)
      deallocate(logp_half_out)
      deallocate(mlev_out)
      deallocate(ilev_out)
      deallocate(weights_out)

      do_prep_vintgr = .TRUE.

END SUBROUTINE clear_vintgr
 ! ----------------------------------------------
 ! ----------------------------------------------
 ! ----------------------------------------------
SUBROUTINE vintgr(kdim1,nlev,nlevec,t,tec)
!
      implicit none
!
      integer(kind=jpim) kdim1,nlev,nlevec
      real(kind=jprb) t(kdim1,nlev),tec(kdim1,nlevec)
!
      integer(kind=jpim) jhor,ilev,jlev
!
!-------------------------------------------------------------------------------
!
      if ( do_prep_vintgr ) then
         write(6,*)'Call prep_vintgr first'
         call abort
      endif
!
      do jlev=1,nlev
          do jhor=1,kdim1
            t(jhor,jlev) = 0._jprb
            do ilev=1,mlev_out(jhor,jlev)
               t(jhor,jlev) = t(jhor,jlev) +               &
                  weights_out(ilev,jhor,jlev)*             &
                  tec(jhor,ilev_out(ilev,jhor,jlev))
            end do
         end do
      end do
!
      return

END SUBROUTINE vintgr
 ! ----------------------------------------------
 ! ----------------------------------------------
 ! ----------------------------------------------
END MODULE integration
