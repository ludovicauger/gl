SUBROUTINE CORMASS3B(YDSPEC)

!**** *CORMASS3B*  - COMPUTE THE MASS CORRECTION IN ALADIN - PART B

!     Purpose.
!     --------
!     This program computes the change in dry surface pressure
!     to maintain the same mass in coupling file and in ALADIN

!**   Interface.
!     ----------
!        *CALL* *CORMASS3B

!        Explicit arguments :     NONE
!        --------------------

!        Implicit arguments :     NONE
!        --------------------

!     Method.
!     -------
!     - Go to grid point space (ESPEREE) ;
!     -   Compute the total vapor water field (Pvap),
!         then the dry-air surface pressure field (Pdry = P - Pvap)
!     -   Uniformally apply the dry-air mass correction to the surface 
!         pressure field.
!     - Go back to spectral  space (EREESPE) ;
!     Externals.
!     ----------

!     Reference.
!     ----------
!        CLIMAT-ARPEGE documentation (Meteo-France, CNRM/GMGEC/EAC)

!     Author.
!     -------
!        Jean Philippe Piedelievre and Michel Deque
!          (from CORMASS written by Pascal Marquet)  *Meteo-France*

!     Modifications.
!     --------------
!        Original : 05-06-16
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     Apr 2008  K. Yessad: use DISGRID instead of DISGRID_C + cleanings
!        R. El Khatib : 23-Apr-2010 use disgrid_mod & diwrgrid_mod
!        K. Yessad (Feb 2012): XMALD moved in YEMDYN, rm obsolete commented lines
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMVERT  , ONLY : YRVAB
USE YOMGEM   , ONLY : YRGEM
USE YOMMP0   , ONLY : MYPROC
USE YEMDYN   , ONLY : YREDYN
USE DISGRID_MOD, ONLY : DISGRID_SEND, DISGRID_RECV
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

REAL(KIND=JPRB):: ZSPS(YRDIM%NSPEC2), ZSPQ(YRDIM%NSPEC2)

REAL(KIND=JPRB):: ZREE  (YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZPSF  (YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZPVF  (YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZDPF  (YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZPDRYF(YRGEM%NGPTOT)

REAL(KIND=JPRB):: ZPSFG  (YRGEM%NGPTOTG)
REAL(KIND=JPRB):: ZPDRYFG(YRGEM%NGPTOTG)

INTEGER(KIND=JPIM):: IOPROC,IFLD,JLEV,JROF

REAL(KIND=JPRB):: ZAPCORM, ZAPDRYF, ZAPDRYI,ZAPSF,ZDA,ZDB,ZZNEW, ZWEIG, ZAPVF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ereespe.intfb.h"
#include "esperee.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE( &
 & XMALD=>YREDYN%XMALD, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NGPTOTG=>YRGEM%NGPTOTG, NGPTOT=>YRGEM%NGPTOT)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CORMASS3B',0,ZHOOK_HANDLE)
!*       1.    START OF ROUTINE.
!              -----------------

!*       1.1   INITIALISISATIONS
!               - - - - - - - - 

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) '    =======  ENTRANCE IN CORMASS3B ======= '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) ' '

! IMPOSED DRY AIR MASS (PA)  
ZAPDRYI=XMALD

IOPROC=1 

IFLD=0

! One proc for IO

!     ------------------------------------------------------------------
!*       3.    COMPUTE THE TOTAL MASS OF WATER VAPOR.  (see SUSPECA*)
!              ------------------------------------------------------

WRITE(NULOUT,*) '  '
WRITE(NULOUT,*) ' COMPUTE THE TOTAL WATER VAPOR MASS '

ZSPS(1:NSPEC2)=YDSPEC%SP(1:NSPEC2)
CALL ESPEREE(1,1,ZSPS,ZPSF)
ZPSF=EXP(ZPSF)
ZPVF= 0.0_JPRB
DO JLEV=1,NFLEVG

  !      *** Compute pressure difference accross layers *** 

  ZDA=YRVAB%VAH(JLEV)-YRVAB%VAH(JLEV-1)
  ZDB=YRVAB%VBH(JLEV)-YRVAB%VBH(JLEV-1)
  DO JROF=1,NGPTOT
    ZDPF(JROF)=ZDA+ZDB*ZPSF(JROF)
  ENDDO

  ZSPQ(1:NSPEC2)=YDSPEC%Q(JLEV,1:NSPEC2)
  CALL ESPEREE(1,1,ZSPQ,ZREE)

  DO JROF=1,NGPTOT
    ZPVF(JROF) = ZPVF(JROF) + ZREE(JROF)*ZDPF(JROF)
  ENDDO

ENDDO !JLEV
DO JROF=1,NGPTOT
  ZPDRYF(JROF) = ZPSF(JROF) -  ZPVF(JROF)
ENDDO

!     ------------------------------------------------------------------
!*       5.    COMPUTE AVERAGE CORRECTION OF MASS. (see ZODIGI, ZODIA)
!      -------------------------------------------------------

IF (MYPROC == IOPROC) THEN

  WRITE(NULOUT,*) ' COMPUTE AVERAGE CORRECTION OF MASS '

  ! Global

  ZAPSF  = 0.0_JPRB
  ZAPDRYF= 0.0_JPRB

  ! Receive

  IFLD=IFLD+1
  CALL DIWRGRID_RECV(1,ZPSF,IFLD,ZPSFG)  
  IFLD=IFLD+1
  CALL DIWRGRID_RECV(1,ZPDRYF,IFLD,ZPDRYFG)  

  ZWEIG=1./REAL(NGPTOTG,JPRB)
  DO JROF=1,NGPTOTG
    ZAPSF  =ZAPSF   +   ZPSFG(JROF)*ZWEIG
    ZAPDRYF=ZAPDRYF + ZPDRYFG(JROF)*ZWEIG
  ENDDO

  ZAPVF =ZAPSF-ZAPDRYF
  ZAPCORM = - ZAPDRYF + ZAPDRYI
  ZZNEW   =   ZAPSF   + ZAPCORM

  WRITE (NULOUT,*) '  '
  WRITE (NULOUT,'(1X,'' MEAN WATER PRESSURE '',f19.8)') ZAPVF
  WRITE (NULOUT,'(1X,'' MEAN IMPO. DRY PRESSURE '',f19.8)') ZAPDRYI
  WRITE (NULOUT,'(1X,'' MEAN FINAL DRY PRESSURE '',f19.8)') ZAPDRYF
  WRITE (NULOUT,*) '  '
  WRITE (NULOUT,'(1X,'' OLD MEAN FINAL TOT PRES '',f19.8)') ZAPSF
  WRITE (NULOUT,'(1X,'' MEAN CORR. OF  DRY PRES '',f19.8)') ZAPCORM
  WRITE (NULOUT,'(1X,'' NEW MEAN FINAL TOT PRES '',f19.8)') ZZNEW
  WRITE (NULOUT,*) '  '

!     ------------------------------------------------------------------
!*       6.    MAKE THE CORRECTION OF MASS AND WRITE ON *FA* FINAL FILE.
!              ---------------------------------------------------------

  DO JROF=1,NGPTOTG
    ZPSFG(JROF)=LOG(ZPSFG(JROF)+ZAPCORM)
  ENDDO

  ! Send

  IFLD=IFLD+1
  CALL DISGRID_SEND(1,ZPSFG,IFLD,ZPSF)
  
ELSE

  ! Send

  IFLD=IFLD+1
  CALL DIWRGRID_SEND(IOPROC,1,ZPSF,IFLD)
  IFLD=IFLD+1
  CALL DIWRGRID_SEND(IOPROC,1,ZPDRYF,IFLD)

  ! Receive

  IFLD=IFLD+1
  CALL DISGRID_RECV(IOPROC,1,ZPSF,IFLD)

ENDIF ! IOPROC

! Go back to spectral space

CALL EREESPE(1,1,ZSPS,ZPSF)
YDSPEC%SP(1:NSPEC2)=ZSPS(1:NSPEC2)

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) '    ==========  END OF CORMASS3B ========= '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' '

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CORMASS3B',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE CORMASS3B
