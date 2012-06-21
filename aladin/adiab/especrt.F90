SUBROUTINE ESPECRT(KDIR)

!**** *ESPECRT* - Computes spectral coeffs of 'TV' (TV defined as RT/Rd) or
!                spectral coeffs of T from TV and Q

!     Purpose.
!     --------
!           COMPUTES SPECTRAL COEFFICIENTS OF 'TV' (i.e., RT/Rd) or T

!**   Interface.
!     ----------
!        *CALL* *ESPECRT(KDIR)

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
!       M. Szczech CNRM/GMAP stage (based on SPECRTDM) 

!     Modifications.
!     --------------
!        Original : 01-03-20
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    O.Spaniel    : 03-04-15 cleaning-a same named entity from modules 
!    C. Fischer   : 03-03-01 Corrected call to ereespe
!    R. Ajjaji    : 03-05-19 correct OpenMP directives for IBM
!    A. Bogatchev : 03-09-22 Phasing to _CY26_r4, introducing the GFL structure
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    Y. Seity     : 04-02-06 new arguments to GPRCP (rain,snow,graupel)
!    A. Bogatchev : 04-10-08 Phasing to CY29
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMSP    , ONLY : SPT      ,SPQ      ,SPW      ,SPS
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NGPBLKS
USE YOMMP    , ONLY : NBSETLEV
USE YOMCST   , ONLY : RD
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YQ, YL, YI,YR, YS, YG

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
#include "einv_trans.h"
#include "edir_trans.h"
END INTERFACE

#include "gprcp.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPECRT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    COMPUTES SPECTRAL COEFFS OF 'TV' OR T
!              -------------------------------------

CALL GSTATS(25,0)

CALL EINV_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)
IF(YQ%LSP) THEN
  CALL EINV_TRANS(PSPSCALAR=SPQ,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
   & PGP=GFL(:,:,YQ%MP,:))  
ENDIF
IF(YL%LSP) THEN
  CALL EINV_TRANS(PSPSCALAR=SPW,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
   & PGP=GFL(:,:,YL%MP,:))  
ENDIF
IF(YI%LSP) THEN
  CALL EINV_TRANS(PSPSCALAR=SPS,KVSETSC=NBSETLEV,KPROMA=NPROMA,&
   & PGP=GFL(:,:,YI%MP,:))  
ENDIF

CALL GSTATS(1038,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) &
!$OMP&PRIVATE(JKGLO,IST,IEND,JLEV,JL,IBL,ZCP,ZR,ZKAP)
DO JKGLO=1,NGPTOT,NPROMA
  IST = 1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1

  CALL GPRCP(NPROMA,IST,IEND,NFLEVG,&
   & GFL(1,1,YQ%MP,IBL),GFL(1,1,YI%MP,IBL),GFL(1,1,YL%MP,IBL),&
   & GFL(1,1,YR%MP,IBL),GFL(1,1,YS%MP,IBL),GFL(1,1,YG%MP,IBL),&
   ZCP,ZR,ZKAP)  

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

CALL EDIR_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZT)

CALL GSTATS(25,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPECRT',1,ZHOOK_HANDLE)
END SUBROUTINE ESPECRT
