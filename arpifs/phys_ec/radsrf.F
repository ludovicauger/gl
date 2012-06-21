      SUBROUTINE RADSRF( KIDIA , KFDIA , KLON
     &                 , LDLAND, LDSICE
     &                 , PALBF , PEMIF, PMU0, PSNM
     &                 , PTS   , PVEG  , PWL
     &                 , PALBD , PALBP , PALB   , PEMIM  )

!**** *RADSRF  - COMPUTES RADIATIVE PROPERTIES OF SURFACE

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *RADSRF* FROM *CALLPAR*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! LDLAND : LOGICAL  : TRUE OVER LAND
! LDSICE : LOGICAL  : TRUE OVER SEA-ICE
! PALBF  : REAL     : FIXED BACKGROUND SURFACE SHORTWAVE ALBEDO
! PEMIF  : REAL     : FIXED BACKGROUND SURFACE LONGWAVE EMISSIVITY
! PMU0   : REAL     : COSINE OF SOLAR ZENITH ANGLE
! PEMIF  : REAL     : FIXED BACKGROUND SURFACE LONGWAVE EMISSIVITY
! PMU0   : REAL     : COSINE OF SOLAR ZENITH ANGLE
! PSNM   : REAL     : SNOW MASS PER UNIT SURFACE
! PTS    : REAL     : SURFACE TEMPERATURE
! PVEG   : REAL     : FRACTIONAL VEGETATION COVER
! PWL    : REAL     : MOISTURE CONTENT OF SKIN RESERVOIR

!     ==== OUTPUTS ===
! PALBD  : REAL     : SURFACE ALBEDO FOR DIFFUSE RADIATION
! PALBP  : REAL     : SURFACE ALBEDO FOR PARALLEL RADIATION
! PALB   : REAL     : AVERAGE SW ALBEDO (DIAGNOSTIC ONLY)
! PEMIM  : REAL     : LW SURFACE EMISSIVITY

!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     J.-J. MORCRETTE  E.C.M.W.F.    91/03/15

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE   E.C.M.W.F.    94/11/15  DIRECT/DIFFUSE ALBEDOS
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R        ,RTT
      USE YOERDI   , ONLY : RSDTSN   ,RALBICE  ,RALBSEA  ,REMISS   ,
     &            REPALB   ,RALFOMI  ,RSALFO   ,RSALBG   ,RSALSLO  ,
     &            RF1SLO   ,RALICED
      USE YOESOIL  , ONLY : RQSNCR   ,RWLMAX
      USE YOESW    , ONLY : RSUN
      USE YOEVEG   , ONLY : RVLT

      IMPLICIT LOGICAL (L)

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      LOGICAL LDLAND(KLON),LDSICE(KLON)

      REAL PALBF(KLON), PEMIF(KLON)
     &  ,  PMU0(KLON) , PSNM(KLON) , PTS(KLON)    , PVEG(KLON) 
     &  ,  PWL(KLON)

      REAL PALBD(KLON,2), PALBP(KLON,2), PALB (KLON), PEMIM(KLON)
!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZALBD(KLON,2), ZALBP(KLON,2)
!     ------------------------------------------------------------------

!*         1.     SURFACE SHORTWAVE ALBEDO AND LONGWAVE EMISSIVITY
!                 ------------------------------------------------


      DO JL=KIDIA,KFDIA
        PEMIM(JL)=REMISS
        ZALBD(JL,1)=PALBF(JL)
        ZALBD(JL,2)=PALBF(JL)
        ZALBP(JL,1)=PALBF(JL)
        ZALBP(JL,2)=PALBF(JL)

!* ALBEDO OVER LAND DEFINING SNOW COVERS OVER BARE LAND AND VEGETATED
!     AREAS, THE LATTER ACCOUNTING FOR PARTIAL MASKING BY THE CANOPY

        IF (LDLAND(JL)) THEN
          ZCVSC=MIN(1.,PSNM(JL)*RQSNCR)
          ZALBS=MIN(RSALBG,MAX(RSALFO,
     &     RSALFO+(PALBF(JL)-RALFOMI)*RSALSLO))
          ZALLAND=ZCVSC*ZALBS+(1.-ZCVSC)*PALBF(JL)

!   ADD THE ICE DEW EFFECT

          IF (ZCVSC.GT.0.) THEN
            ZF1=MIN(1.,MAX(0.,(PALBF(JL)-RALFOMI)*RF1SLO))
            ZF2=MIN(1.,MAX(0.,(RTT-PTS(JL))/RSDTSN))
            ZWLMX=RWLMAX*((1.-PVEG(JL))+PVEG(JL)*RVLT)
            ZALD=ZF1*ZF2*PWL(JL)/ZWLMX*RALICED
            ZALLAND=MAX(ZALLAND,ZALD)
          ENDIF

          ZALBD(JL,1)=ZALLAND
          ZALBD(JL,2)=ZALLAND
          ZALBP(JL,1)=ZALLAND
          ZALBP(JL,2)=ZALLAND


!* ALBEDO OVER SEA-ICE

        ELSEIF (LDSICE(JL)) THEN
          ZALBD(JL,1)=RALBICE
          ZALBD(JL,2)=RALBICE
          ZALBP(JL,1)=RALBICE
          ZALBP(JL,2)=RALBICE

        ELSE

!* ALBEDO OVER OPEN SEA (TAYLOR ET AL., 1997)

          ZALBD(JL,1)=RALBSEA
          ZALBD(JL,2)=RALBSEA
          ZALPAR=0.037/(1.1*PMU0(JL)**1.4+0.15)
          ZALBP(JL,1)=ZALPAR
          ZALBP(JL,2)=ZALPAR
        ENDIF


        ZALBD(JL,1)=MAX(ZALBD(JL,1),REPALB)
        ZALBD(JL,2)=MAX(ZALBD(JL,2),REPALB)
        ZALBP(JL,1)=MAX(ZALBP(JL,1),REPALB)
        ZALBP(JL,2)=MAX(ZALBP(JL,2),REPALB)

        PALBD(JL,1)=ZALBD(JL,1)
        PALBD(JL,2)=ZALBD(JL,2)
        PALBP(JL,1)=ZALBP(JL,1)
        PALBP(JL,2)=ZALBP(JL,2)

        PALB(JL)=RSUN(1)*PALBD(JL,1)+RSUN(2)*PALBD(JL,2)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADSRF
