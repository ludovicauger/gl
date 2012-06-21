!options xopt(noeval)
subroutine hlcldia (                             &
!     scalars and logicals 
     &              kcall,    knhor,   knlev,    &
     &              kstart,   kstop,   kstep,    &
!
!     diagnostic arrays   
     &              ptotcov,  pf,      phalf,    &
     &              pclch,    pclcm,   pclcl,    & 
     &              pclct,    cdlock             )
!     ======================================================
!     PURPOSE:
!
!     Subroutine to compute diagnostic cloud covers 
!     for high cloud cover (pclch), medium clouds 
!     (pclcm) and low clouds ( pclcl) and total cloud
!     cover (pclct)
!
!     METHOD: 
!     ------------------------------------------------------
!     A combination of random and maximum overlaps. 
!     Maximum overlaps are computed for high clouds, 
!     for medium clouds and for low clouds respectively.
!     These computations are done between selected pressure 
!     levels. Finally total cloud cover 'pclct' is computed 
!     from a random overlap assumption between 'pclch',
!     'pclcm' and pclcl. 
!     ------------------------------------------------------
!     AUTHOR: Bent H. Sass, DMI.
! 
!     MODIFICATIONS: 
!     Original version 2006-04-18
!
!     ======================================================
!     1. DECLARATIONS.
! 
!     1.1 MODULES USED:
!
use parkind1  ,only : jpim, jprb
use yomhook   ,only : lhook, dr_hook
!
!     1.2 OTHER DECLARATIONS:
!     
      implicit none                                                           
!                                                                             
! Scalars 
!
integer(kind=jpim),intent(in)    ::  kcall    ! mode of call 
integer(kind=jpim),intent(in)    ::  knhor    ! hor. loop dimension
integer(kind=jpim),intent(in)    ::  knlev    ! number of vert. lev.
integer(kind=jpim),intent(in)    ::  kstart   ! start index of loops
integer(kind=jpim),intent(in)    ::  kstop    ! end index of loops 
integer(kind=jpim),intent(in)    ::  kstep    ! step no. in forecast
!
! Diagnostic variables 
!
real(kind=jprb),   intent(in)    ::  ptotcov(knhor,knlev)
!                                    fractional cloud cover
real(kind=jprb),   intent(in)    ::  pf(knhor,knlev)
!                                    full level pressure (Pa) 
real(kind=jprb),   intent(in)    ::  phalf(knhor,0:knlev)
!                                    half level pressure (Pa)
real(kind=jprb),   intent(inout) ::  pclch(knhor)
real(kind=jprb),   intent(inout) ::  pclcm(knhor)
real(kind=jprb),   intent(inout) ::  pclcl(knhor)
real(kind=jprb),   intent(inout) ::  pclct(knhor)
character(len=7)  ,intent(in)    ::  cdlock
! 
!========================================================================
!     Other declarations  
!
real(kind=jprb)      ::   zllow(knhor)
real(kind=jprb)      ::   zsighig
real(kind=jprb)      ::   zsigmed
real(kind=jprb)      ::   zsiglow
real(kind=jprb)      ::   zsigvlow
real(kind=jprb)      ::   zhig
real(kind=jprb)      ::   zmed
real(kind=jprb)      ::   zlow
real(kind=jprb)      ::   zvlow

real(kind=jprb)      ::   zhook_handle
!
integer(kind=jpim)   ::   ikhig(knhor)
integer(kind=jpim)   ::   ikmed(knhor)
integer(kind=jpim)   ::   iklow(knhor)
integer(kind=jpim)   ::   ikvlow(knhor)
integer(kind=jpim)   ::   indexh(knhor)
integer(kind=jpim)   ::   indexm(knhor)
integer(kind=jpim)   ::   indexl(knhor)
integer(kind=jpim)   ::   indexvl(knhor)


integer(kind=jpim)   ::   jl,  jk
!
if (lhook) call dr_hook('hlcldia',0,zhook_handle)
! 
!     ===================================================================   
!     1.  Initialization of pressure thesholds
! 
      zsighig  =0.100_jprb
      zsigmed  =0.500_jprb
      zsiglow  =0.800_jprb 
      zsigvlow =0.980_jprb
!
      do jl=kstart,kstop
        ikhig(jl)  =knlev
        ikmed(jl)  =knlev
        iklow(jl)  =knlev 
        ikvlow(jl) =knlev
        indexh(jl) =0_jpim
        indexm(jl) =0_jpim
        indexl(jl) =0_jpim 
        indexvl(jl)=0_jpim
        pclch(jl)  =0.0_jprb
        pclcm(jl)  =0.0_jprb
        pclcl(jl)  =0.0_jprb
        pclct(jl)  =0.0_jprb 
        zllow(jl)  =0.0_jprb
      enddo 
!
      do jk=knlev,1,-1  
        do jl=kstart,kstop
          zvlow = zsigvlow*phalf(jl,knlev)
          zlow  = zsiglow *phalf(jl,knlev)
          zmed  = zsigmed *phalf(jl,knlev)
          zhig  = zsighig *phalf(jl,knlev)
!
          if( (pf(jl,jk) < zvlow).and. (indexvl(jl) ==0) ) then 
            ikvlow(jl) =jk
            indexvl(jl)=1_jpim
          endif
!
          if( (pf(jl,jk) < zlow).and. (indexl(jl) ==0) ) then
            iklow(jl) =jk
            indexl(jl)=1_jpim
          endif
!
          if( (pf(jl,jk) < zmed).and. (indexm(jl) ==0) ) then
            ikmed(jl) =jk
            indexm(jl)=1_jpim
          endif
!
          if( (pf(jl,jk) < zhig).and. (indexh(jl) ==0) ) then
            ikhig(jl) =jk
            indexh(jl)=1_jpim
          endif
!
        enddo
      enddo 
!
        do jl=kstart,kstop
          do jk=ikhig(jl),ikmed(jl)-1 
            pclch(jl)=max( pclch(jl), ptotcov(jl,jk) )
          enddo 
        enddo 
        do jl=kstart,kstop
          do jk=ikmed(jl),iklow(jl)-1
            pclcm(jl)=max( pclcm(jl), ptotcov(jl,jk) )
          enddo
        enddo
        do jl=kstart,kstop
          do jk=iklow(jl),ikvlow(jl)-1
            pclcl(jl)=max( pclcl(jl), ptotcov(jl,jk) )
          enddo
        enddo
        do jl=kstart,kstop
          do jk=ikvlow(jl),knlev
            zllow(jl)=max( zllow(jl), ptotcov(jl,jk) )
          enddo
        enddo
!
!       Finally compute total cloud cover from a random 
!       overlap assumption:
!
        do jl=kstart,kstop
          pclct(jl)=1.0_jprb - &
  &       (1.0_jprb -pclch(jl))*(1.0_jprb -pclcm(jl))*  &
  &       (1.0_jprb -pclcl(jl))*(1.0_jprb -zllow(jl))
        enddo

!  ======================================================
if(lhook)  call dr_hook('hlcldia',1,zhook_handle)
end subroutine hlcldia
