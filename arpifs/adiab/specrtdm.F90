SUBROUTINE SPECRTDM(KDIR)

!**** *SPECRT* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *SPECRTDM(KDIR)

!        Explicit arguments :
!        --------------------
!        None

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
!        Clive Temperton  *ECMWF*

!     Modifications.
!     --------------
!        Original : 94-05-16
!        Modified : 95-12-22 M.Hamrud    Change of ZT etc. layout
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        F.Rabier : 95-12-12 Also computes T from TV and Q
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - one dummy argument less in CALL SPEREE.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 04-02-06: Y. Seity : new arguments to GPRCP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS
USE YOMMP    , ONLY : NBSETLEV
USE YOMCST   , ONLY : RD
USE YOMGFL , ONLY : GFL
USE YOM_YGFL , ONLY : YQ, YL, YI,YR,YS,YG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIR 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZT(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB) :: ZCP (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZR  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZKAP(NPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: IEND, IST, JKGLO, JL, JLEV, IBL  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "inv_trans.h"
#include "dir_trans.h"
END INTERFACE

#include "gprcp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPECRTDM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------


!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV' OR T
!              -------------------------------------

CALL GSTATS(25,0)

CALL INV_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
IF(YQ%LSP) THEN
  CALL INV_TRANS(PSPSCALAR=SPQ,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
   & PGP=GFL(:,:,YQ%MP,:))  
ENDIF
IF(YL%LSP) THEN
  CALL INV_TRANS(PSPSCALAR=SPW,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
   & PGP=GFL(:,:,YL%MP,:))  
ENDIF
IF(YI%LSP) THEN
  CALL INV_TRANS(PSPSCALAR=SPS,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
   & PGP=GFL(:,:,YI%MP,:))  
ENDIF

CALL GSTATS(1038,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP&PRIVATE(JKGLO,IST,IEND,JLEV,JL,IBL,ZCP,ZR,ZKAP)
DO JKGLO=1,NGPTOT,NPROMA
  IST =1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,&
    & GFL(1,1,YQ%MP,IBL),GFL(1,1,YI%MP,IBL),GFL(1,1,YL%MP,IBL),&
    & GFL(1,1,YR%MP,IBL),GFL(1,1,YS%MP,IBL),GFL(1,1,YG%MP,IBL),ZCP,ZR,ZKAP)  

  IF (KDIR == 0) THEN
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZT(JL,JLEV,IBL)=ZR(JL,JLEV)*ZT(JL,JLEV,IBL)/RD
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JL=IST,IEND
        ZT(JL,JLEV,IBL)=RD*ZT(JL,JLEV,IBL)/ZR(JL,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1038,1)

CALL DIR_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)

CALL GSTATS(25,1)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPECRTDM',1,ZHOOK_HANDLE)
END SUBROUTINE SPECRTDM
