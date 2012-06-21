SUBROUTINE SUSHFCE(KGL1,KGL2,KNUMB,KSTGLO,PTT0,PQT0,PSPT0)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
USE YOMDPHY  , ONLY : NGP
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD    ,RD       ,RG    ,RKAPPA

USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
USE YOMCT0   , ONLY : LIOGPP   ,LMESSP
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : NLOSP
USE YOMGEM   , ONLY : VBH      ,VAH
USE YOMJG    , ONLY : LRDQERR  ,NOFCEF   ,&
                     &NPCKFFCE ,NEXPBFCE
USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,NLATPBF
USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBQ   ,FCEBUF   ,NSTAFCEB
USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
USE PTRGPD   , ONLY : MVFITM

#ifdef DOC

!**** *SUSHFCE*  - ROUTINE FOR GENERATING BACKGROUND ERRORS OF
!****              HUMIDITY.

!     PURPOSE.
!     --------

!        GENERATE BACKGROUND ERRORS OF SPECIFIC HUMIDITY.

!**   INTERFACE.
!     ----------

!        *CALL* *SUSHFCE(..)*

!        INPUT:
!           *PSPT0*   - FIRST GUESS SURFACE PRESSURE
!           *PTT0*    - FIRST GUESS TEMPERATURE
!           *PQT0*    - FIRST GUESS SPECIFIC HUMIDITY

!        IMPLICIT OUTPUT:
!                      BACKGROUND ERRORS FOR SPECIFIC HUMIDITY ARE
!                      WRITTEN TO THE BACKGROUND ERROR BUFFER.

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        W. HECKLEY    *ECMWF*  91:09:25 CHANGED TO RUN BELOW STEPO
!        Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                            Use of MIOLIB for IO on forecast error files
!        W. HECKLEY 04:02:92 - Change of record order on MIO file
!        Bill Heckley 30:03:92 - IO scheme
!        Per Unden 95-10-05 - Vary humidity errors depending on RH and T
!        Per Unden 95-11-28 - Vary humidity errors with p and L/S mask
!        Per Unden 96-02-29 - Set stratospheric value very low
!        M.Hamrud  96-03-12 - Preparation for message passing
!        L.Isaksen 96-07-07 - Fix for message passing
!        M.Fisher  96-12-13 - Removed SUSHFCE from JGNR.
!        A.Simmons 96-11-04 - Remove setting of low stratospheric errors
!        Per Unden 97-03-04 - Use Tetens formula wirh new constants
!        A.Simmons 99-10-25 - Set low errors above lapse-rate tropopause

!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KGL1,KGL2,KNUMB,KSTGLO
REAL_B   ,INTENT(IN)  :: PTT0(NPROMA,NFLEVG)
REAL_B   ,INTENT(IN)  :: PQT0(NPROMA,NFLEVG)
REAL_B   ,INTENT(IN)  :: PSPT0(NPROMA)
REAL_B,TARGET  :: ZFCE   (NPROMA,NOFCEF)
REAL_B,POINTER :: ZFCEQ  (:,:)


INTEGER_B :: ILTROP(NPROMA)
INTEGER_B :: ILEVM2

REAL_B :: ZPRSHO(NPROMA,0:NFLEVG)
REAL_B :: ZPRSFO(NPROMA,NFLEVG)
REAL_B :: ZGP (NPROMA,NGP)
REAL_B :: ZSTAB

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IPCT, IST, ISTC, JLEV, JROF, IDUM

!     LOCAL REAL SCALARS
REAL_B :: RTICECU, ZA, ZALSM, ZB, ZC, ZEPESRP, ZP0, ZQT0, ZRHERR, ZRHFG

#include "fcttrm.h"
#include "fcttre.h"


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE


IF (LMESSP) THEN
  IST   = 1
  IEND  = KNUMB
  ISTC  = 1
  IENDC = KNUMB
ELSE
  IST   = NDIST(KGL1)
  IEND  = NDIEND(KGL2)
  ISTC  = NCIST(KGL1)
  IENDC = NCIEND(KGL2)
ENDIF
IPCT = NLATPBF(KGL1)

!     ------------------------------------------------------------------

!*    0.1   SET-UP
!           ------


!*    0.2   READ SURFACE FIELDS
!           -------------------

CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,&
            &GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,&
            &ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

!*    0.3   READ BACKGROUND ERRORS
!           ----------------------

CALL SC2RDG (NPROMA,IPCT,NOFCEF,IDUM,NDGSA,&
 &FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,.FALSE.,&
 &ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)

!     ------------------------------------------------------------------

!*    1.    FIND SURFACE PRESSURE
!           ---------------------

IF (NLOSP == 1) THEN
  DO JROF=IST,IEND
    ZPRSHO(JROF,NFLEVG)= PSPT0(JROF)
  ENDDO
ELSE
  DO JROF=IST,IEND
    ZPRSHO(JROF,NFLEVG)= EXP(PSPT0(JROF))
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    2.    COMPUTE PRESSURES OF ETA LEVELS
!           -------------------------------

CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

!*    3.    COMPUTE THE BACKGROUND RELATIVE HUMIDITY
!           AND ASSIGN RELAIVE HUMIDITY ERROR
!*          COMPUTE THE SPECIFIC HUMIDITY ERROR
!           -----------------------------------

IF(LECMWF) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZQT0 = MAX(_ZERO_, PQT0(JROF,JLEV))
      ZRHFG=(ZPRSFO(JROF,JLEV)*ZQT0)&
       &/((_ONE_+RETV*ZQT0)*FOEEWM(PTT0(JROF,JLEV)))
      ZRHERR=-0.002_JPRB*PTT0(JROF,JLEV)&
       &-0.0033_JPRB*ABS(PTT0(JROF,JLEV)-273._JPRB)&
       &+0.25_JPRB*ZRHFG - 0.35_JPRB*ABS(ZRHFG-0.4_JPRB) + 0.70_JPRB
      ZRHERR=MIN(0.18_JPRB,MAX(0.06_JPRB,ZRHERR))
      ZEPESRP=FOEEWM(PTT0(JROF,JLEV))/ZPRSFO(JROF,JLEV)
      ZFCEQ(JROF,JLEV) = ZRHERR*ZEPESRP  / ( _ONE_ - ZRHFG*RETV*ZEPESRP )**2
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZQT0 = MAX(_ZERO_, PQT0(JROF,JLEV))
      ZRHFG=(ZPRSFO(JROF,JLEV)*ZQT0*(RETV+_ONE_))&
       &/((_ONE_+RETV*ZQT0)*ES(PTT0(JROF,JLEV)))
      ZRHERR=-0.002_JPRB*PTT0(JROF,JLEV)&
       &-0.0033_JPRB*ABS(PTT0(JROF,JLEV)-273._JPRB)&
       &+0.25_JPRB*ZRHFG - 0.35_JPRB*ABS(ZRHFG-0.4_JPRB) + 0.70_JPRB
      ZRHERR=MIN(0.18_JPRB,MAX(0.06_JPRB,ZRHERR))
      ZFCEQ(JROF,JLEV) = ZRHERR*&
       &ES(PTT0(JROF,JLEV)) * (RETV+_ONE_)*ZPRSFO(JROF,JLEV) /&
       &( (RETV+_ONE_)*ZPRSFO(JROF,JLEV) - ZRHFG*RETV*&
       &ES(PTT0(JROF,JLEV)) )**2
    ENDDO
  ENDDO
ENDIF


!     LIMIT ERRORS IN Q ABOVE 850MB to 125% OF Q
!     NOTE IF Q = 0 KG/KG or NEG THEN ZERO ERROR 
!     IS RESET TO 2.5E-06

IF (.NOT.(LRDQERR)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZQT0 = MAX(_ZERO_, PQT0(JROF,JLEV))
      IF (ZPRSFO(JROF,JLEV) .LT. 850.0E02_JPRB) THEN
        ZFCEQ(JROF,JLEV) = &
     &  MIN(ZFCEQ(JROF,JLEV),1.25_JPRB*ZQT0)
      ENDIF
      ZFCEQ(JROF,JLEV) = MAX(ZFCEQ(JROF,JLEV),2.5E-06_JPRB)
    ENDDO
  ENDDO
ENDIF

!     REDUCE THE ERRORS IN THE STRATOSPHERE TO TAKE INTO ACCOUNT
!     TRAPPING OF WATER VAPOUR BY THE TROPOPAUSE.
!     CHOSE A VERY LOW VALUE TO INHIBIT DRIFT

!     USE LAPSE_RATE DEFINITION TO DETERMINE TROPOPAUSE

ILEVM2=NFLEVG-2
DO JROF=IST,IEND
   ILTROP(JROF)=ILEVM2
ENDDO

DO JLEV=1,ILEVM2
   DO JROF=IST,IEND
      IF (ZPRSFO(JROF,JLEV) >= 7.E3_JPRB .AND.&
        &    ZPRSFO(JROF,JLEV) <= 5.E4_JPRB) THEN
             ZSTAB=ZPRSFO(JROF,JLEV+1)*(PTT0(JROF,JLEV+2)-PTT0(JROF,JLEV))/&
        &   (PTT0(JROF,JLEV+1)*(ZPRSFO(JROF,JLEV+2)-ZPRSFO(JROF,JLEV)))+&
        &    RD*PTT0(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)
         IF (ILTROP(JROF) == ILEVM2 .AND. ZSTAB > RKAPPA) THEN
            ILTROP(JROF)=JLEV
         ENDIF
      ELSE IF (ZPRSFO(JROF,JLEV) > 5.E4_JPRB .AND. ILTROP(JROF) == ILEVM2)THEN
         ILTROP(JROF)=JLEV-1
      ENDIF
   ENDDO
ENDDO

DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    IF (JLEV <= ILTROP(JROF)) THEN
         ZFCEQ(JROF,JLEV) = 1.E-8_JPRB
    ENDIF
    ZFCEQ(JROF,JLEV) = MAX(ZFCEQ(JROF,JLEV),1.E-8_JPRB)
  ENDDO
ENDDO

!*       3.3   REDUCE ERRORS AT LOW LEVELS OVER SEA

ZA=_HALF_
ZB=125.E02_JPRB
ZC=_TWO_
ZP0=800.E02_JPRB
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    IF(ZPRSFO(JROF,JLEV) > ZP0) THEN
      ZALSM=ZA*(_ONE_-ZGP(JROF,MVFITM))
      ZFCEQ(JROF,JLEV) =&
       &ZFCEQ(JROF,JLEV) *&
       &( _ONE_-ZALSM + ZALSM*EXP( -( (ZPRSFO(JROF,JLEV)-ZP0)/ZB )**ZC ) )
    ENDIF
  ENDDO
ENDDO

!*       4.   WRITE ERRORS TO BACKGROUND ERROR BUFFER

CALL SC2WRG (NPROMA,IPCT,NOFCEF,IDUM,NDGSA,&
   &FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,.FALSE.,&
   &ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSHFCE
