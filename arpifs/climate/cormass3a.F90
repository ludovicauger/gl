SUBROUTINE CORMASS3A(YDGEOMETRY,YDEDYN,YDSPEC)

!**** *CORMASS3A*  - COMPUTE THE MASS CORRECTION IN ALADIN - PART A

!     Purpose.
!     --------
!     This program computes the mass in the coupling file

!**   Interface.
!     ----------
!        *CALL* *CORMASS3A

!        Explicit arguments :     NONE
!        --------------------

!        Implicit arguments :     NONE
!        --------------------

!     Method.
!     -------
!     - Go to grid point space (ESPEREE) ;
!     -   Compute the total vapor water field (Pvap),
!         then the dry-air surface pressure field (Pdry = P - Pvap)
!         pressure field.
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
!        R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!        K. Yessad (Feb 2012): XMALD moved in YEMDYN, rm obsolete commented lines.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT   
USE YOMMP0   , ONLY : MYPROC
USE YEMDYN   , ONLY : TEDYN
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TEDYN)         ,INTENT(INOUT) :: YDEDYN
TYPE(SPECTRAL_FIELD),INTENT(IN)    :: YDSPEC

REAL(KIND=JPRB):: ZSPS (YDGEOMETRY%YRDIM%NSPEC2),  ZSPQ  (YDGEOMETRY%YRDIM%NSPEC2)

REAL(KIND=JPRB):: ZREE  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZPSF  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZPVF  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZDPF  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB):: ZPDRYF(YDGEOMETRY%YRGEM%NGPTOT)

REAL(KIND=JPRB):: ZPVFG  (YDGEOMETRY%YRGEM%NGPTOTG)
REAL(KIND=JPRB):: ZPDRYFG(YDGEOMETRY%YRGEM%NGPTOTG)

INTEGER(KIND=JPIM):: IOPROC,IFLD,JLEV,JROF

REAL(KIND=JPRB) :: ZAPDRYF, ZAPVF, ZDA, ZDB, ZWEIG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "esperee.intfb.h"

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CORMASS3A',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDVAB=>YDGEOMETRY%YRVAB, YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & XMALD=>YDEDYN%XMALD, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG)
!*       1.    START OF ROUTINE.
!              -----------------

!*       1.1   INITIALISISATIONS
!               - - - - - - - - 

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) '    =======  ENTRANCE IN CORMASS3A ======= '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) ' '

IOPROC=1 

IFLD=0

! One proc for IO

!     ------------------------------------------------------------------
!*       3.    COMPUTE THE TOTAL MASS OF WATER VAPOR.  (see SUSPECA*)
!              ------------------------------------------------------

WRITE(NULOUT,*) '  '
WRITE(NULOUT,*) ' COMPUTE THE TOTAL WATER VAPOR MASS '

ZSPS(1:NSPEC2)=YDSPEC%SP(1:NSPEC2)
CALL ESPEREE(YDGEOMETRY,1,1,ZSPS,ZPSF)
ZPSF=EXP(ZPSF)
ZPVF= 0.0_JPRB
DO JLEV=1,NFLEVG

  !      *** Compute pressure difference accross layers *** 

  ZDA=YDVAB%VAH(JLEV)-YDVAB%VAH(JLEV-1)
  ZDB=YDVAB%VBH(JLEV)-YDVAB%VBH(JLEV-1)
  DO JROF=1,NGPTOT
    ZDPF(JROF)=ZDA+ZDB*ZPSF(JROF)
  ENDDO

  ZSPQ(1:NSPEC2)=YDSPEC%Q(JLEV,1:NSPEC2)
  CALL ESPEREE(YDGEOMETRY,1,1,ZSPQ,ZREE)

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

  ZAPVF  = 0.0_JPRB
  ZAPDRYF= 0.0_JPRB

  ! Receive

  IFLD=IFLD+1
  CALL DIWRGRID_RECV(YDGEOMETRY,1,ZPVF,IFLD,ZPVFG)
  IFLD=IFLD+1
  CALL DIWRGRID_RECV(YDGEOMETRY,1,ZPDRYF,IFLD,ZPDRYFG)

  ZWEIG=1./REAL(NGPTOTG,JPRB)
  DO JROF=1,NGPTOTG
    ZAPVF  =ZAPVF   +   ZPVFG(JROF)*ZWEIG
    ZAPDRYF=ZAPDRYF + ZPDRYFG(JROF)*ZWEIG
  ENDDO

  WRITE (NULOUT,*) '  '
  WRITE (NULOUT,'(1X,'' MEAN DRIVER DRY PRESSURE '',f19.8)') ZAPDRYF
  WRITE (NULOUT,'(1X,'' MEAN DRIVER WATER PRESSURE '',f19.8)') ZAPVF
  WRITE (NULOUT,*) '  '
  XMALD=ZAPDRYF

ELSE

  ! Send

  IFLD=IFLD+1
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOPROC,1,ZPVF,IFLD)  
  IFLD=IFLD+1
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IOPROC,1,ZPDRYF,IFLD)
  XMALD=0.0_JPRB

ENDIF ! IOPROC

WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) '    ==========  END OF CORMASS3A ========= '
WRITE(NULOUT,*) '    ====================================== '
WRITE(NULOUT,*) ' '
WRITE(NULOUT,*) ' '

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CORMASS3A',1,ZHOOK_HANDLE)
END SUBROUTINE CORMASS3A
