!OPTIONS XOPT(NOEVAL)
subroutine hltridiag(knhor,      knlev,     kstart,  &
     &               kstop,      pvarm,     pa,      &
     &               pc   ,      ptime,     pct,     &
     &               psource,    pvarp,     pzb,     & 
     &               pzy,        pzom,      pbet     )
!     -----------------------------------------------------------------
!     PURPOSE: 
!                 
!     Solves a tridiagonal system of equations. 
!     Conceived for a variable 'pvarm' at a full level
!
!     The standard version of this scheme is designed for a flux
!     boundary condition at the surface level, but
!     this routine also is suitable for solving a system with
!     a zero (value) boundary condition (like for the horizontal wind)
!     In that case pc(nlev) has to be nonzero, and contains K
!     in surface layer.
!
!
!     ------------------------------------------------------------------
!     INTERFACE  :  subroutine 'hltridiag' is called 
!     ------------  from subroutine 'hlvcbr'        
!
!     EXTERNAL SUBROUTINES:  none
!     ----------------------     
!
!     AUTHOR:   Original version from Joan Cuxart 1999-09-20 
!               Update   version from B.H.Sass    2005-09-26
!
!     ==================================================================
!     1. Declarations. 
!     ==================================================================
!     1.1 MODULES USED  
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
!
!      1.2 ARGUMENT DECLARATIONS
!     ------------------------------------------------------------------     
      implicit none                                                           
!                                                                             
integer(kind=jpim),  intent(in)     ::   knhor
integer(kind=jpim),  intent(in)     ::   knlev
integer(kind=jpim),  intent(in)     ::   kstart
integer(kind=jpim),  intent(in)     ::   kstop
!
real(kind=jprb)   ,  intent(in)     ::   ptime
real(kind=jprb)   ,  intent(in)     ::   pct
!
real(kind=jprb)   ,  intent(in)     ::   pvarm(knhor,knlev)
real(kind=jprb)   ,  intent(in)     ::   pa(knhor,knlev) 
real(kind=jprb)   ,  intent(in)     ::   pc(knhor,knlev)
real(kind=jprb)   ,  intent(in)     ::   psource(knhor,knlev)
!
real(kind=jprb)   ,  intent(out)    ::   pvarp(knhor,knlev)
!
real(kind=jprb)   ,  intent(inout)  ::   pzb(knhor,knlev)
real(kind=jprb)   ,  intent(inout)  ::   pzy(knhor,knlev)
real(kind=jprb)   ,  intent(inout)  ::   pzom(knhor,knlev) 
real(kind=jprb)   ,  intent(inout)  ::   pbet(knhor)
! 
!
!  1.3  OTHER DECLARATIONS 
!  ------------------------- 
!
integer(kind=jpim)   ::   i, ik
real(kind=jprb)      ::   ZHOOK_HANDLE
!
IF (LHOOK) CALL DR_HOOK('HLTRIDIAG',0,ZHOOK_HANDLE)
!
!  2.   Solution 
!  -------------------------
!
      do ik=knlev,1,-1
        do i=kstart,kstop
          pzy(i,ik)=pvarm(i,ik) + ptime*psource(i,ik)
          pzb(i,ik)=1.-pct*(pa(i,ik)+pc(i,ik))
          pzom(i,ik)=0.
        enddo
      enddo
!
      do i=kstart,kstop
        pbet(i)=pzb(i,1)
        pvarp(i,1)=pzy(i,1)/pbet(i)
      enddo
!
      do ik=2,knlev
        do i=kstart,kstop
          pzom(i,ik)=pct*pc(i,ik-1)/pbet(i)
          pbet(i)=pzb(i,ik) -pct*pa(i,ik)*pzom(i,ik)
          pvarp(i,ik)=(pzy(i,ik) -pct*pa(i,ik)*pvarp(i,ik-1))/pbet(i)
        enddo
      enddo
!
      do ik=knlev-1,1,-1
        do i=kstart,kstop
          pvarp(i,ik)=pvarp(i,ik) -pzom(i,ik+1)*pvarp(i,ik+1)
        enddo
      enddo
!
!     ----------------------------------------------------------
if (lhook) call dr_hook('hltridiag',1,zhook_handle)
end subroutine hltridiag
