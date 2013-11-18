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
      integer(kind=jpim) nlev_in,nlev_out
      integer(kind=jpim) maxlev_ilev
!
      real(kind=jprb) ah(nlev+1),bh(nlev+1),ahec(nlevec+1),bhec(nlevec+1)
!
      integer(kind=jpim) jhor,jlev
!
!-------------------------------------------------------------------------------
!
      nlev_in     = nlevec
      nlev_out    = nlev
      maxlev_ilev = nlevec
!
      if ( .not. do_prep_vintgr ) call clear_vintgr
!
      allocate(logp_full_in(kdim1,nlev_in))
      allocate(logp_half_in(kdim1,nlev_in+1))
      allocate(logp_full_out(kdim1,nlev_out))
      allocate(logp_half_out(kdim1,nlev_out+1))
      allocate(mlev_out(kdim1,nlev_out))
      allocate(ilev_out(kdim1,nlev_out,maxlev_ilev))
      allocate(weights_out(kdim1,nlev_out,maxlev_ilev))
!
!$omp critical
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
      ahec(nlev_in+1) = 0._jprb
      bhec(nlev_in+1) = 1._jprb
      do jlev=nlev_in,1,-1
         ahec(jlev) = 2._jprb*afec(jlev) - ahec(jlev+1)
         bhec(jlev) = 2._jprb*bfec(jlev) - bhec(jlev+1)
      end do
!
      ahec(1) = afec(1)/sqrt(2._jprb)
      bhec(1) = 0._jprb
!$omp end critical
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
      do jlev=1,nlev_in
         do jhor=1,kdim1
            logp_full_in(jhor,jlev) = log(afec(jlev)+bfec(jlev)*psec(jhor) )
         end do
      end do
!
      do jlev=1,nlev_in+1
         do jhor=1,kdim1
            logp_half_in(jhor,jlev) = log(ahec(jlev)+bhec(jlev)*psec(jhor) )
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
      do jhor=1,kdim1
         do jlev=1,nlev
            t(jhor,jlev) = 0._jprb
            do ilev=1,mlev_out(jhor,jlev)
               t(jhor,jlev) = t(jhor,jlev) +               &
                  weights_out(jhor,jlev,ilev)*             &
                  tec(jhor,ilev_out(jhor,jlev,ilev))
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
