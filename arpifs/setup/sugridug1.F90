SUBROUTINE SUGRIDUG1(YDGFL)

!**** *SUGRIDUG1*  - Initialize the upper air grid-point fields using
!                    artificial data

!     Purpose.
!     --------
!           Initialize the upper air gridpoint fields of the model
!           using artificial data

!**   Interface.
!     ----------
!        *CALL* *SUGRIDUG1

!        Explicit arguments :
!        ------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      George Mozdzynski *ECMWF*
!      Original : 97-09-22 

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : YRGEM
USE YOM_YGFL , ONLY : YGFL
USE YOMLAP   , ONLY : YRLAP

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
REAL(KIND=JPRB),ALLOCATABLE :: ZZQT0(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSPQ(:)

INTEGER(KIND=JPIM) :: ICEND, IENDC, IM, IPCT, IPT, ISP, ISTC, J, JLEV, JMLOC, JN, JSTGLO &
 & , IBL, IFLD,JGFL  

LOGICAL :: LLINIT0
REAL(KIND=JPRB) :: ZQMAX, ZQMIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm3.intfb.h"
#include "speree.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDUG1',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & YQ=>YGFL%YQ, &
 & NPROMA=>YRDIM%NPROMA, NSMAX=>YRDIM%NSMAX, NSPEC2=>YRDIM%NSPEC2, &
 & NUMP=>YRDIM%NUMP, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YDGFL%GFL, &
 & MYMS=>YRLAP%MYMS, NASM0=>YRLAP%NASM0)
!     ------------------------------------------------------------------

LLINIT0=.TRUE.
IPT=0
! Set Gridpoint part of GFL to ZERO
DO JGFL=1,NUMFLDS
  IF(YCOMP(JGFL)%LGP) THEN
    GFL(:,:,JGFL,:) =0.0_JPRB
  ENDIF
ENDDO

IF( YQ%LGP )THEN
  ALLOCATE (ZZQT0(NGPTOT,NFLEVG))
  ALLOCATE (ZSPQ(NSPEC2))
  ZSPQ(:)=0.0_JPRB
  ZZQT0(:,:)=0.0_JPRB
  ZQMIN= 0.25E-5_JPRB
  ZQMAX= 0.01_JPRB
  DO JLEV=1,NFLEVG
    DO JMLOC=1,NUMP
      IM = MYMS(JMLOC)
      DO JN=IM,NSMAX
        ISP = NASM0(IM)+(JN-IM)*2
        ZSPQ(ISP)=1.E-09_JPRB * IM * JN * JLEV &
         & / ( REAL(NSMAX*NSMAX,JPRB) * REAL(NFLEVG,JPRB) )  
        IF (IM  /=  0) THEN
          ZSPQ(ISP+1)=0.0_JPRB
        ENDIF
      ENDDO
    ENDDO
    IF (NUMP > 0.AND. MYMS(1) == 0) THEN
      ZSPQ(NASM0(0))=ZQMIN+ (ZQMAX-ZQMIN)*&
       & MAX(0.0_JPRB,REAL(2*JLEV,JPRB)/REAL(NFLEVG,JPRB)-1.0_JPRB)  
    ENDIF
    CALL SPEREE(1,1,ZSPQ,ZZQT0(1,JLEV))
  ENDDO
  DEALLOCATE(ZSPQ)
ENDIF

!     ------------------------------------------------------------------

!*       ADD TO UPPER AIR GRIDPOINT WORKFILE.
!        ------------------------------------

IF(YQ%LGP) THEN
  DO JSTGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    IPCT=1
    ISTC=1
    IENDC=ICEND
    IBL=(JSTGLO-1)/NPROMA+1
    IFLD=0
    DO JLEV=1,NFLEVG
      DO J=ISTC,IENDC
        GFL(J,JLEV,YQ%MP,IBL)= ZZQT0(JSTGLO+J-1,JLEV)
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (ALLOCATED(ZZQT0)) DEALLOCATE (ZZQT0)

WRITE(NULOUT,'(A,A)') ' SUGRIDUG1 : STATISTICS FOR ALL ','GFL FIELDS'
DO JGFL=1,NUMFLDS
  WRITE(NULOUT,'(A)') YCOMP(JGFL)%CNAME
  CALL GPNORM3 (GFL,NDIM,JGFL)
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRIDUG1',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDUG1
