      SUBROUTINE SUSHFCE(KGL1,KGL2,KNUMB,KSTGLO,PTT0,PQT0,PSPT0)

      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA
      USE YOMDPHY  , ONLY : NGP
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOMCT0   , ONLY : LIOGPP   ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : VBH      ,VAH
      USE YOMJG    , ONLY : LIOFCE   ,NIOFCE   ,NOFCEF   ,NPCKFFCE ,
     &            NEXPBFCE
      USE YOMIOS   , ONLY : NIOGPP   ,NPCKFGP  ,NEXPBGP
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NLATPBF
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

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)  :: KGL1,KGL2,KNUMB,KSTGLO
      REAL   ,INTENT(IN)  :: PTT0(NPROMA,NFLEVG)
      REAL   ,INTENT(IN)  :: PQT0(NPROMA,NFLEVG)
      REAL   ,INTENT(IN)  :: PSPT0(NPROMA)
      REAL,TARGET  :: ZFCE   (NPROMA,NOFCEF)
      REAL,POINTER :: ZFCEQ  (:,:)



      REAL ZPRSHO(NPROMA,0:NFLEVG)
      REAL ZPRSFO(NPROMA,NFLEVG)
      REAL ZGP (NPROMA,NGP)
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

      CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &            GPPBUF,NLENGPPB,NSTAGPPB(IPCT),KSTGLO,LIOGPP,
     &            ISTC,IENDC,NPCKFGP,NEXPBGP,ZGP)

!*    0.3   READ BACKGROUND ERRORS
!           ----------------------

      CALL SC2RDG (NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     & FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,LIOFCE,
     & ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

      ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)

!     ------------------------------------------------------------------

!*    1.    FIND SURFACE PRESSURE
!           ---------------------

      IF (NLOSP.EQ.1) THEN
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
            ZQT0 = MAX(0., PQT0(JROF,JLEV))
            ZRHFG=(ZPRSFO(JROF,JLEV)*ZQT0)
     &       /((1.+RETV*ZQT0)*FOEEWM(PTT0(JROF,JLEV)))
            ZRHERR=-0.002*PTT0(JROF,JLEV)
     &         -0.0033*ABS(PTT0(JROF,JLEV)-273.)
     &         +0.25*ZRHFG - 0.35*ABS(ZRHFG-0.4) + 0.70
            ZRHERR=MIN(0.18,MAX(0.06,ZRHERR))
            ZEPESRP=FOEEWM(PTT0(JROF,JLEV))/ZPRSFO(JROF,JLEV)
            ZFCEQ(JROF,JLEV) = ZRHERR*
     &       ZEPESRP  / ( 1. - ZRHFG*RETV*ZEPESRP )**2
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            ZQT0 = MAX(0., PQT0(JROF,JLEV))
            ZRHFG=(ZPRSFO(JROF,JLEV)*ZQT0*(RETV+1.))
     &       /((1.+RETV*ZQT0)*ES(PTT0(JROF,JLEV)))
            ZRHERR=-0.002*PTT0(JROF,JLEV)
     &         -0.0033*ABS(PTT0(JROF,JLEV)-273.)
     &         +0.25*ZRHFG - 0.35*ABS(ZRHFG-0.4) + 0.70
            ZRHERR=MIN(0.18,MAX(0.06,ZRHERR))
            ZFCEQ(JROF,JLEV) = ZRHERR*
     &       ES(PTT0(JROF,JLEV)) * (RETV+1.)*ZPRSFO(JROF,JLEV) /
     &       ( (RETV+1.)*ZPRSFO(JROF,JLEV) - ZRHFG*RETV*
     &       ES(PTT0(JROF,JLEV)) )**2
          ENDDO
        ENDDO
      ENDIF


!     REDUCE THE ERRORS IN THE STRATOSPHERE TO TAKE INTO ACCOUNT
!     TRAPPING OF WATER VAPOUR BY THE TROPOPAUSE.
!     CHOSE A VERY LOW VALUE TO INHIBIT DRIFT

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          IF (ZPRSFO(JROF,JLEV).LT. 1.0E4) THEN
            ZFCEQ(JROF,JLEV) = 1.25E-8
          ENDIF
          ZFCEQ(JROF,JLEV) = MAX(ZFCEQ(JROF,JLEV),1.25E-8)
        ENDDO
      ENDDO

!*       3.3   REDUCE ERRORS AT LOW LEVELS OVER SEA

      ZA=0.5
      ZB=125.E02
      ZC=2.0
      ZP0=800.E02
      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          IF(ZPRSFO(JROF,JLEV).GT.ZP0) THEN
            ZALSM=ZA*(1.-ZGP(JROF,MVFITM))
            ZFCEQ(JROF,JLEV) =
     &           ZFCEQ(JROF,JLEV) *
     &   ( 1.-ZALSM + ZALSM*EXP( -( (ZPRSFO(JROF,JLEV)-ZP0)/ZB )**ZC ) )
          ENDIF
        ENDDO
      ENDDO

!*       4.   WRITE ERRORS TO BACKGROUND ERROR BUFFER

      CALL SC2WRG (NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     &   FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,LIOFCE,
     &   ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSHFCE
