SUBROUTINE WRMLFPL(CDCONF)

!**** *WRMLFPL*  - writes out the model level and sfc fields in GRIB
!                  lagged mode
!     Purpose.
!     --------
!     Write out the model level and sfc fields in GRIB

!**   Interface.
!     ----------
!        *CALL* *WRMLFP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!        - spectral part would only work if input-resol = output resol
!          for vertical and horizontal resolution
!        - surface fields pp. without any fluxes ...

!     Externals.   MODMSEC - modify GRIB headers, output resolution
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Nils Wedi *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-02-20 adapted from WRMLPPG,WRHFPG
!       R. El Khatib 98-10-05 calling sequence to extfpf
!       R. El Khatib : 99-03-09 Simplify fullpos control
!       Modified : 99-03-26  J Teixeira    Surface tiling
!       R. El Khatib : 99-12-28 remove poles rows
!       D.Dent       : 00-09-01 convert from MPE to MPL
!       R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : LSPLITOUT
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY :     NCONF    ,&
 & LFDBOP   ,LOBSC1  
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMVAR   , ONLY : LTWBGV   ,LTWCGL
USE YOMGRB   , ONLY :                 &
 & NGRBBV   ,&
 & NGRBTCW  ,NGRBTCWV ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,&
 & NGRBCP   ,NGRBSF   ,NGRBMSL  ,NGRBSDOR ,NGRBTCC  ,&
 & NGRB10U  ,NGRB10V  ,NGRB2T   ,NGRB2D   ,NGRBSWL2 ,&
 & NGRBSR   ,NGRBE    ,NGRBSWL3 ,NGRBCCC  ,NGRBLCC  ,&
 & NGRBMCC  ,NGRBHCC  ,NGRBSRC  ,NGRBRO   ,NGRBTCO3 ,&
 & NGRBIEWS ,NGRBINSS ,NGRBISHF ,NGRBIE   ,NGRBSWL4 ,&
 & NGRBCSF  ,NGRBLSF  ,NGRBFAL  ,NGRBFSR  ,NGRBFLSR ,&
 & NGRB149  ,NGRB150  ,NGRB153  ,NGRB154  ,NGRBBLH  ,&
 & NGRB241  ,NGRB242  ,NGRB249    
USE YOMCST   , ONLY : RDAY     ,RG
USE YOMAFN   , ONLY : GFP_PHYDS
USE YOMFPC   , ONLY :    MFPPHY   ,NFPPHY
USE YOMFPG   , ONLY :    NFPRGPL  ,NFPRGPG  ,NFPRGPLX
USE YOMDFPB  , ONLY : HFPBUF
USE PTRFP4   , ONLY : YRQGFP
USE YOMFPDIM , ONLY : NFPBFOUT
USE YOMFPSC2 , ONLY : NFPROMA
USE YOETHF   , ONLY : RHOH2O
USE YOESOIL  , ONLY : RDAW

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
CHARACTER(LEN=1)                 :: CDCONF ! Argument NOT used
INTEGER(KIND=JPIM), EXTERNAL :: ISRCHEQ

CHARACTER (LEN = 1) ::  CLMODE

REAL(KIND=JPRB),ALLOCATABLE :: ZREAL(:,:)

INTEGER(KIND=JPIM),ALLOCATABLE  :: IFLDGB(:),IFLDPT(:)
INTEGER(KIND=JPIM),ALLOCATABLE  :: IGRIBIOGG(:,:)

INTEGER(KIND=JPIM) :: IEND, IGGMAX, IGRIBCD, II, IJUMP, IPOS, ISKIP, IST, J, JF, JFLD

LOGICAL :: LLPHY, LLBV

REAL(KIND=JPRB) :: ZD1, ZD2, ZD3, ZD4, ZSCALE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "prepfdb.intfb.h"
#include "wrbudg.intfb.h"
#include "wroutgpgb.intfb.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

IF (LHOOK) CALL DR_HOOK('WRMLFPL',0,ZHOOK_HANDLE)
IF( NFPCT0 <= 0 ) LSPLITOUT=.FALSE.

CLMODE = 'a'

!     *  COMPUTE FIELD POINTERS

LLPHY=CDCONF == 'I'

IF (LLPHY.AND.(NFPPHY) > 0) THEN
  ALLOCATE(IFLDGB(NFPBFOUT))
  ALLOCATE(IFLDPT(NFPBFOUT))
  ALLOCATE(IGRIBIOGG(2,NFPBFOUT))
ENDIF

!*       1.1   PREPARE FDB

IF(LFDBOP) THEN
  CALL PREPFDB
ENDIF

!      -----------------------------------------------------------

!*       4.0   WRITE OUT SURFACE GRID POINT FIELDS
!              -----------------------------------

IF ( LLPHY.AND..NOT.(LTWBGV.OR.LTWCGL).AND.&
   & (LMPHYS.OR.LEPHYS).OR.LOBSC1.OR.NCONF == 131 ) THEN  

!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IGGMAX=0
  LLBV=.FALSE.
  DO JFLD=1,NFPBFOUT

    IGRIBCD = GFP_PHYDS(YRQGFP%ICOD(JFLD))%IGRIB
    IPOS  = ISRCHEQ(NFPPHY,MFPPHY,1,IGRIBCD)
    IF( IPOS <= NFPPHY ) THEN
! writing out only if one of the following
      IF((IGRIBCD == NGRBTCC ).OR.(IGRIBCD == NGRB10U ).OR.&
         & (IGRIBCD == NGRB10V ).OR.(IGRIBCD == NGRB2T  ).OR.&
         & (IGRIBCD == NGRB2D  ).OR.(IGRIBCD == NGRBCCC ).OR.&
         & (IGRIBCD == NGRBLCC ).OR.(IGRIBCD == NGRBMCC ).OR.&
         & (IGRIBCD == NGRBHCC ).OR.(IGRIBCD == NGRBBLH ).OR.&
         & (IGRIBCD == NGRBIEWS).OR.(IGRIBCD == NGRBINSS).OR.&
         & (IGRIBCD == NGRBISHF).OR.(IGRIBCD == NGRBIE  ).OR.&
         & (IGRIBCD == NGRBFAL ).OR.&
         & (IGRIBCD == NGRBMSL ).OR.(IGRIBCD == NGRBFSR ).OR.&
         & (IGRIBCD == NGRBFLSR).OR.(IGRIBCD == NGRBTCW ).OR.&
         & (IGRIBCD == NGRBTCWV).OR.(IGRIBCD == NGRBTCO3).OR.&
         & (IGRIBCD == NGRB149).OR.(IGRIBCD == NGRB150).OR.&
         & (IGRIBCD == NGRB153).OR.(IGRIBCD == NGRB154).OR.&
         & (IGRIBCD == 194).OR.(IGRIBCD == NGRB241).OR.&
         & (IGRIBCD == NGRB242).OR.(IGRIBCD == NGRB249))&
         & THEN  
        IGGMAX = IGGMAX+1
        IGRIBIOGG(1,IGGMAX) = IGRIBCD
        IGRIBIOGG(2,IGGMAX) = 0
        IFLDPT(IGGMAX) = JFLD
        IFLDGB(IGGMAX) = IGRIBCD
      ENDIF
      IF(IGRIBCD == NGRBBV ) LLBV=.TRUE.
    ELSE
      WRITE(NULOUT,'(A,I3.3)')&
       & ' FIELD IN BUFFER BUT PP NOT REQUESTED ...',IGRIBCD             
    ENDIF

  ENDDO

  IJUMP = MIN(NFPRGPL,NFPROMA)
  ALLOCATE(ZREAL(NFPRGPL,IGGMAX))

  DO JF=1,IGGMAX
    IGRIBCD = IGRIBIOGG(1,JF)

    II=0
    DO IST=1,NFPRGPL,IJUMP
      IEND  = MIN(IST+IJUMP-1,NFPRGPL)
      ISKIP = IEND-IST+1
      DO J=IST,IEND
        ZREAL(J,JF) = HFPBUF(II*IJUMP+(IFLDPT(JF)-1)*ISKIP+J-IST+1)
      ENDDO
      II = II+NFPBFOUT
    ENDDO

!*       4.2   SCALINGS FOR ECMWF MARS ARCHIVING

    ZD1 = RDAW(1)
    ZD2 = RDAW(2)
    ZD3 = RDAW(3)
    ZD4 = RDAW(4)

    IF    (IGRIBCD == NGRBSWL1 ) THEN
      ZSCALE = 1.0_JPRB/(RHOH2O*ZD1)
    ELSEIF(IGRIBCD == NGRBSD  ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBLSP ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBCP  ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBSF  ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBSWL2) THEN
      ZSCALE = 1.0_JPRB/(RHOH2O*ZD2)
    ELSEIF(IGRIBCD == NGRBSR  ) THEN
      ZSCALE = 1.0_JPRB/RG
    ELSEIF(IGRIBCD == NGRBE   ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBSWL3) THEN
      ZSCALE = 1.0_JPRB/(RHOH2O*ZD3)
    ELSEIF(IGRIBCD == NGRBSRC ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBRO  ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBSWL4) THEN
      ZSCALE = 1.0_JPRB/(RHOH2O*ZD4)
    ELSEIF(IGRIBCD == NGRBCSF ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBLSF ) THEN
      ZSCALE = 1.0_JPRB/RHOH2O
    ELSEIF(IGRIBCD == NGRBFSR ) THEN
      ZSCALE = 1.0_JPRB/RG
    ELSEIF(IGRIBCD == NGRBSDOR) THEN
      ZSCALE = 1.0_JPRB/RG
    ELSE
      ZSCALE = 1.0_JPRB
    ENDIF
    IF(ZSCALE /= 1.0_JPRB) THEN
      DO J=1,NFPRGPL
        ZREAL(J,JF) = ZREAL(J,JF)*ZSCALE
      ENDDO
    ENDIF
    
  ENDDO

!  Gather global fields and write out
  IF(IGGMAX > 0) THEN
    CALL WROUTGPGB(ZREAL,NFPRGPL,NFPRGPG,NFPRGPLX,IGGMAX,IGRIBIOGG,'s',CLMODE)
  ENDIF

  DEALLOCATE(ZREAL)

! Write out "budget record"

  IF(LLBV) CALL WRBUDG

ENDIF

!     ---------------------------------------------------------------

IF (LLPHY.AND.(NFPPHY) > 0) THEN
  DEALLOCATE(IFLDGB)
  DEALLOCATE(IFLDPT)
  DEALLOCATE(IGRIBIOGG)
ENDIF
IF (LHOOK) CALL DR_HOOK('WRMLFPL',1,ZHOOK_HANDLE)

!     ---------------------------------------------------------------

END SUBROUTINE WRMLFPL

