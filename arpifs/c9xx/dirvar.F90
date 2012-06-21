SUBROUTINE DIRVAR (KLAT,KLON,KLAT0,KLON0,KPP,KNPT,KNPT0,&
 & KNCO,KNJQ,KNIQ,KNIP,KLEN,PZI,PZ0,PSLAC,PSLOC,PCLOC)  

!     PURPOSE.
!     --------

!       Calculation of directional variances

!**   INTERFACE.
!     ----------

!     CALL DIRVAR (KLAT,KLON,KLAT0,KLON0,KPP,KNPT,KNPT0
!    $,KNCO,KNJQ,KNIQ,KNIP,KLEN,PZI,PZ0,PSLAC,PSLOC,PCLOC)
!        KLAT  = number of latitudes of the final grid
!        KLON  = number of longitudes of the final grid
!        KLAT0 = number of latitudes of the initial grid
!        KLON0 = number of longitudes of the initial grid
!        KPP   = size of the box (odd and at least KLAT0/KLAT)
!        KNPT  = number of points of the final grid (KLAT*KLON if no reduction)
!        KLEN  = First length of the output field (may be different from KNPT)
!        KNCO  = KPP*KPP
!        KNPT0 = KLAT0*KLON0
!        KNJQ  = KLAT*KPP
!        KNIQ  = KLON*KPP
!        KNIP  = number of longitudes on a latitude circle (final grid)
!        PZI   = interpolated field (output)
!        PZ0   = initial field
!        PSLAC = sine of the latitude in the subgrid
!        PSLOC = sine of the longitude in the subgrid
!        PCLOC = cosine of the longitude in the subgrid

!     METHOD.
!     -------

!       The orography is first calculated on a subgrid of the final grid.
!       Each value is taken at the nearest point of the initial grid.
!       Then the variances are computed from this grid.

!     EXTERNALS.
!     ----------

!        TRACARE

!     AUTHORS.
!     --------

!         M. HORTAL  ECMWF  NOV '92

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,GLOPO    ,FACDI

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNPT0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNJQ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNIQ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM)               :: KLON ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON0 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNPT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNCO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNIP(KLAT) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PZI(KLEN,4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ0(KNPT0) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLAC(KNJQ) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLOC(KNIQ,KLAT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLOC(KNIQ,KLAT) 
REAL(KIND=JPRB) ::ZSLAC(KNCO),ZSLOC(KNCO),ZCLOC(KNCO)&
 & ,ZSLAR(KNCO),ZSLOR(KNCO),ZCLOR(KNCO),ZH1((KPP-2)*2+1)&
 & ,ZH2((KPP-2)*2+1)  
INTEGER(KIND=JPIM) :: IXY(KNCO)

INTEGER(KIND=JPIM) :: ICOMPT, IM, IMID, INDICE, INUMDI, INUMP,&
 & IX, IY, J, JCH, JI, JJ, JK, JL, JM, JM1, &
 & JM2  

REAL(KIND=JPRB) :: ZPI, ZSI, ZX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "tracare.intfb.h"

!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------

IF (LHOOK) CALL DR_HOOK('DIRVAR',0,ZHOOK_HANDLE)
IF(MOD(KPP,2) /= 1.OR.KPP < 3) THEN
  WRITE(0,*) '  UNABLE TO COMPUTE OROGRAPHIC DIRECTIONAL',' VARIANCES'
  WRITE(0,*) '  SUBROUTINE DIRVAR, KPP=',KPP
  CALL ABOR1('DIRVAR: ABOR1 CALLED')
ENDIF
IMID=KPP-1
INUMDI=(KPP-2)*2+1
ZPI=2.0_JPRB*ASIN(1.0_JPRB)

!     1.1 Setting initial values to zero.

DO JCH=1,4
  DO J=1,KNPT
    PZI(J,JCH)=0.0_JPRB
  ENDDO
ENDDO

!     1.2 Bulk summation.

!     Calculation of the coordinates of the points in the box

ICOMPT=0
DO JJ=1,KLAT

  DO JL=1,KPP
    DO JK=1,KPP
      ZSLAC((JL-1)*KPP+JK)=PSLAC((JJ-1)*KPP+JL)
    ENDDO
  ENDDO

  DO JI=1,KNIP(JJ)
    INDICE=ICOMPT+JI

    DO JL=1,KPP
      DO JK=1,KPP
        ZSLOC((JL-1)*KPP+JK)=PSLOC((JI-1)*KPP+JK,JJ)
        ZCLOC((JL-1)*KPP+JK)=PCLOC((JI-1)*KPP+JK,JJ)
      ENDDO
    ENDDO

!     Coordinate transform.

    CALL TRACARE (ZSLAC,ZSLOC,ZCLOC,ZSLAR,ZSLOR,ZCLOR,KNCO,&
     & SLAPO,GLAPO,SLOPO,GLOPO,FACDI,NPOTYP)  

    DO JM=1,KNCO

!     Loop in the box : the nearest value is taken.

      ZSLAR(JM)=MIN(1.0_JPRB,MAX(-1.0_JPRB,ZSLAR(JM)))
      IY=INT(1.0_JPRB+REAL(KLAT0,JPRB)*ACOS(ZSLAR(JM))/ZPI)
      IY=MIN(IY,KLAT0)
      ZSI=MAX(0.0_JPRB,SIGN(1.0_JPRB,ZSLOR(JM)))
      ZCLOR(JM)=MIN(1.0_JPRB,MAX(-1.0_JPRB,ZCLOR(JM)))
      ZX=(ZSI*ACOS(ZCLOR(JM))+(1.0_JPRB-ZSI)*(2.0_JPRB*ZPI-ACOS(ZCLOR(&
       & JM))))*REAL(KLON0,JPRB)/ZPI/2.0_JPRB  
      IX=1+MOD(INT(ZX),KLON0)
      IXY(JM)=(IY-1)*KLON0+IX
    ENDDO
    DO JCH=1,2
      DO JM1=1,KPP
        ZH1(JM1)=0.0_JPRB
        ZH2(JM1)=0.0_JPRB
        DO JM2=1,KPP
          IF(JCH == 1) THEN
!     W-E VARIANCE (ALONG STRIPES OF THE SAME LATITUDE)
            IM=JM2+(JM1-1)*KPP
            ZH1(JM1)=ZH1(JM1)+PZ0(IXY(IM))/KPP
            ZH2(JM1)=ZH2(JM1)+PZ0(IXY(IM))*PZ0(IXY(IM))/KPP
          ENDIF
          IF(JCH == 2) THEN
!     N-S VARIANCE (ALONG STRIPES OF THE SAME LONGITUDE)
            IM=JM1+(JM2-1)*KPP
            ZH1(JM1)=ZH1(JM1)+PZ0(IXY(IM))/KPP
            ZH2(JM1)=ZH2(JM1)+PZ0(IXY(IM))*PZ0(IXY(IM))/KPP
          ENDIF
        ENDDO
        PZI(INDICE,JCH)=PZI(INDICE,JCH)+(ZH2(JM1)-ZH1(JM1)*ZH1(JM1))/KPP
      ENDDO
      DO JM1=1,INUMDI
        ZH1(JM1)=0.0_JPRB
        ZH2(JM1)=0.0_JPRB
        INUMP=KPP-IABS(JM1-IMID)
        DO JM2=1,INUMP
          IF(JCH == 1) THEN
!     NW-SE VARIANCE
            IF(JM1 <= IMID) THEN
              IM=(IMID-JM1)*KPP+1+(JM2-1)*(KPP+1)
            ELSE
              IM=JM1-IMID+1+(JM2-1)*(KPP+1)
            ENDIF
          ELSE
!     NE-SW VARIANCE
            IF(JM1 <= IMID) THEN
              IM=JM1+1+(JM2-1)*(KPP-1)
            ELSE
              IM=(JM1-IMID+1)*KPP+(JM2-1)*(KPP-1)
            ENDIF
          ENDIF
          ZH1(JM1)=ZH1(JM1)+PZ0(IXY(IM))
          ZH2(JM1)=ZH2(JM1)+PZ0(IXY(IM))*PZ0(IXY(IM))
        ENDDO
        PZI(INDICE,JCH+2)=PZI(INDICE,JCH+2)+(ZH2(JM1)-&
         & ZH1(JM1)*ZH1(JM1)/INUMP)  
      ENDDO
      PZI(INDICE,JCH+2)=PZI(INDICE,JCH+2)/(KPP*KPP-2)
    ENDDO

  ENDDO

  ICOMPT=ICOMPT+KNIP(JJ)
ENDDO

IF (LHOOK) CALL DR_HOOK('DIRVAR',1,ZHOOK_HANDLE)
END SUBROUTINE DIRVAR
