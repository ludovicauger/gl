      SUBROUTINE RADSRF
     & ( KIDIA , KFDIA  , KLON   , KLEVS
     & , LDLAND, LDSICE
     & , PALBF , PMU0   , PSNM   , PTS   
!    R , PUCFL , PVCFL
     & , PVEG  , PWL    , PWSA
     & , PALBD , PALBP  , PALB   , PEMIR, PEMIW, PEMIT
     & )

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
! PMU0   : REAL     : COSINE OF SOLAR ZENITH ANGLE
! PSNM   : REAL     : SNOW MASS PER UNIT SURFACE
! PTS    : REAL     : SURFACE TEMPERATURE
! PUCFL  : REAL     : 10M U-WIND
! PVCFL  : REAL     : 10M V-WIND
! PVEG   : REAL     : FRACTIONAL VEGETATION COVER
! PWL    : REAL     : MOISTURE CONTENT OF SKIN RESERVOIR
! PWSA   : REAL     : MULTI-LAYER SOIL MOISTURE CONTENT

!     ==== OUTPUTS ===
! PALBD  : REAL     : SURFACE ALBEDO FOR DIFFUSE RADIATION
! PALBP  : REAL     : SURFACE ALBEDO FOR PARALLEL RADIATION
! PALB   : REAL     : AVERAGE SW ALBEDO (DIAGNOSTIC ONLY)
! PEMIR  : REAL     : SURFACE LONGWAVE EMISSIVITY OUTSIDE WINDOW
! PEMIW  : REAL     : SURFACE LONGWAVE WINDOW EMISSIVITY
! PEMIT  : REAL     : SURFACE LONGWAVE EMISSIVITY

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
!     J.-J. MORCRETTE  ECMWF 94/11/15  DIRECT/DIFFUSE ALBEDOS
!     J.-J. MORCRETTE 96/06/07  moisture dep. emissiv. / spectral alb.  
!     PJANSSEN/JJMORCRETTE ECMWF     96/11/07  WIND DEPENDENT SEA ALBEDO
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : RTT
      USE YOERAD   , ONLY : NSW      ,NTSW
      USE YOERDI   , ONLY : RSDTSN   ,REMISD   ,REMISL   ,REMISN   ,
     &            REMISS   ,REPALB   ,RALFOMI  ,RSALFO   ,RSALBG   ,
     &            RSALSLO  ,RF1SLO   ,RALICED
      USE YOESOIL  , ONLY : RWCAP    ,RWPWP    ,RQSNCR   ,RWLMAX
      USE YOELW    , ONLY : NINT     ,TSTAND   ,XP
      USE YOESW    , ONLY : RSUN
      USE YOEVEG   , ONLY : RVLT

      IMPLICIT LOGICAL (L)

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      LOGICAL LDLAND(KLON),LDSICE(KLON)

      REAL PALBF(KLON), PMU0(KLON) , PSNM(KLON) , PTS(KLON) 
!cc     R  ,  PUCFL(KLON), PVCFL(KLON)
     &  ,  PVEG(KLON) , PWL(KLON)  , PWSA(KLON,KLEVS)

      REAL PALBD(KLON,NSW), PALBP(KLON,NSW), PALB (KLON)
     &  ,  PEMIR(KLON)    , PEMIW(KLON)    , PEMIT(KLON)
!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZALBD(KLON,NSW)  , ZALBP(KLON,NSW)
!cc     R  ,  ZALBSD(KLON)     , ZALBSP(KLON)
     &  ,  ZBSPE(KLON)      , ZBSUR(KLON)       , ZEMIT(KLON)
!cc     R  ,  ZF(KLON)         , ZMUIN(KLON)       , ZSLOP(KLON)
     &  ,  ZTS(KLON)        
!cc     R  , ZALBF(KLON)
!cc     R  , ZWEIGHT(KLON,NSW) , ZWIND(KLON)       ,  ZWTOT(KLON) 
!     ------------------------------------------------------------------

!*         1.     INITIAL CALCULATIONS
!                 --------------------


!      print 9100,NTSW,NSW,TSTAND
 9100 format(1x,'NTSW=',I2,' NSW=',I2,' TSTAND=',F6.1)      
      DO JL=KIDIA,KFDIA
        PEMIR(JL)=REMISS
        PALB(JL) =0.
        ZBSUR(JL)=0.
        ZEMIT(JL)=0.
        ZTS(JL)  =(PTS(JL)-TSTAND)/TSTAND
!      ZWTOT(JL)=0.
      ENDDO
!      print *,' RADSRF after 101'

      DO JSW=1,NSW
        DO JL=KIDIA,KFDIA
          ZALBD(JL,JSW)=PALBF(JL)
          ZALBP(JL,JSW)=PALBF(JL)
!      ZWEIGHT(JL,JSW)=(1.-PVEG(JL))*RWEIGS(JSW)+PVEG(JL)*RWEIGV(JSW)
!      ZWTOT(JL)=ZWTOT(JL)+RSUN(JSW)*ZWEIGHT(JL,JSW) 
        ENDDO
      ENDDO
!      print *,' RADSRF after 103'

!      DO 104 JL=KIDIA,KFDIA
!      ZALBF(JL)=PALBF(JL)/ZWTOT(JL)
! 104  CONTINUE


!     ------------------------------------------------------------------       

!*         2.     SURFACE LONGWAVE WINDOW EMISSIVITY
!                 ----------------------------------


!*         2.1    DEPENDENCE OF WINDOW EMISSIVITY ON SOIL MOISTURE
!                 ------------------------------------------------

      DO JL=KIDIA,KFDIA

        IF (LDLAND(JL)) THEN
          ZCVSC=MIN(1.,PSNM(JL)*RQSNCR)
          ZPROP = MAX(0., MIN(1., (PWSA(JL,1)-RWPWP)/(RWCAP-RWPWP) ) )
          ZDELEM= (REMISL-REMISD)*(1.-ZPROP)
          ZEMILW= MIN( REMISL, REMISL-ZDELEM )
          PEMIW(JL)=ZCVSC*REMISN+(1.-ZCVSC)*ZEMILW
!* DESERT LAND EMISSIVITY 
          IF (PSNM(JL).EQ.0. .AND. PALBF(JL).GT. 0.30 .AND.
     &     PVEG(JL).LT.0.01) THEN
            PEMIW(JL)=REMISD
          ENDIF   

!* ALBEDO OVER SEA-ICE

        ELSEIF (LDSICE(JL)) THEN
          PEMIW(JL)=REMISN

!* ALBEDO OVER OPEN SEA

        ELSE
          PEMIW(JL)=REMISS
        ENDIF
      ENDDO
!      print *,' RADSRF after 211'
!      print 9211,(PEMIR(JL),JL=KIDIA,KFDIA)
!      print 9212,(PEMIW(JL),JL=KIDIA,KFDIA)
 9211 format(1x,'RADSRF PEMIR ',20F6.3)     
 9212 format(1x,'RADSRF PEMIW ',20F6.3)     



!*         2.2    AVERAGE EMISSIVITY OVER LONGWAVE SPECTRUM
!                 -----------------------------------------

!      print *,'RADSRF NINT=',NINT
      DO JNU=1,NINT 
        DO JL=KIDIA,KFDIA
          ZBSPE(JL) = XP(1,JNU)+ZTS(JL)*(XP(2,JNU)+ZTS(JL)*(XP(3,JNU)
     &     +ZTS(JL)*(XP(4,JNU)+ZTS(JL)*(XP(5,JNU)+ZTS(JL)*(XP(6,JNU)
     &     )))))
          ZBSUR(JL)=ZBSUR(JL)+ZBSPE(JL)
          IF (JNU.EQ.3 .OR. JNU.EQ.4) THEN
            ZEMIT(JL)=ZEMIT(JL)+ZBSPE(JL)*PEMIR(JL)
          ELSE   
            ZEMIT(JL)=ZEMIT(JL)+ZBSPE(JL)*PEMIW(JL)
          ENDIF
        ENDDO
      ENDDO
!      print *,' RADSRF after 222'
!      print 9222,(ZBSUR(JL),JL=KIDIA,KFDIA)
 9222 format(1x,'RADSRF ZBSUR ',20F6.1)     
!      print 9223,(ZEMIT(JL),JL=KIDIA,KFDIA)
 9223 format(1x,'RADSRF ZEMIT ',20F6.1)     
      DO JL=KIDIA,KFDIA
        PEMIT(JL)=ZEMIT(JL)/ZBSUR(JL)
      ENDDO
!      print *,' RADSRF after 223'
!      print 9224,(PEMIT(JL),JL=KIDIA,KFDIA)
 9224 format(1x,'RADSRF PEMIT ',20F6.1)     


!     ----------------------------------------------------------------          

!*         3.     SURFACE SHORTWAVE ALBEDO
!                 ------------------------




!*         3.1    LAND AND SEA ICE
!                 ----------------

      DO JSW=1,NSW
        DO JL=KIDIA,KFDIA

!* ALBEDO OVER LAND DEFINING SNOW COVERS OVER BARE LAND AND VEGETATED
!     AREAS, THE LATTER ACCOUNTING FOR PARTIAL MASKING BY THE CANOPY

          IF (LDLAND(JL)) THEN
            ZCVSC=MIN(1.,PSNM(JL)*RQSNCR)
            ZALBS=MIN(RSALBG,MAX(RSALFO,
     &       RSALFO+(PALBF(JL)-RALFOMI)*RSALSLO))
            ZALLAND=ZCVSC*ZALBS+(1.-ZCVSC)*PALBF(JL)

!   ADD THE ICE DEW EFFECT

            IF (ZCVSC.GT.0.) THEN
              ZF1=MIN(1.,MAX(0.,(PALBF(JL)-RALFOMI)*RF1SLO))
              ZF2=MIN(1.,MAX(0.,(RTT-PTS(JL))/RSDTSN))
              ZWLMX=RWLMAX*((1.-PVEG(JL))+PVEG(JL)*RVLT)
              ZALD=ZF1*ZF2*PWL(JL)/ZWLMX*RALICED
              ZALLAND=MAX(ZALLAND,ZALD)
            ENDIF

            ZALBD(JL,JSW)=ZALLAND
            ZALBP(JL,JSW)=ZALLAND


!* ALBEDO OVER SEA-ICE after Morassutti (1991)

          ELSEIF (LDSICE(JL)   .AND. JSW.EQ.1 ) THEN
            IF (PTS(JL).LE.272.15) THEN
              ZALBD(JL,JSW)=0.70
              ZALBP(JL,JSW)=0.70
            ELSEIF (PTS(JL).GT.272.15 .AND. PTS(JL).LE.277.15) THEN
              ZALBI=0.70-0.04*(PTS(JL)-272.15)
              ZALBD(JL,JSW)=ZALBI
              ZALBP(JL,JSW)=ZALBI
            ELSEIF (PTS(JL).GT.277.15) THEN
              ZALBD(JL,JSW)=0.50
              ZALBP(JL,JSW)=0.50
            ENDIF
          ELSEIF (LDSICE(JL)   .AND. JSW.GT.1 ) THEN
            IF (PTS(JL).LE.272.15) THEN
              ZALBD(JL,JSW)=0.50
              ZALBP(JL,JSW)=0.50
            ELSEIF (PTS(JL).GT.272.15 .AND. PTS(JL).LE.277.15) THEN
              ZALBI=0.50-0.06*(PTS(JL)-272.15)
              ZALBD(JL,JSW)=ZALBI
              ZALBP(JL,JSW)=ZALBI
            ELSEIF (PTS(JL).GT.277.15) THEN
              ZALBD(JL,JSW)=0.20
              ZALBP(JL,JSW)=0.20
            ENDIF
          ENDIF
        ENDDO
      ENDDO
!      print *,' RADSRF after 312'


!*         3.2    OCEAN ALBEDO
!                 ------------

!      ISEA=0
!      DO 321 JL=KIDIA,KFDIA
!      IF (.NOT.LDLAND(JL).AND. .NOT.LDSICE(JL)) THEN
!         ISEA=ISEA+1
!         ZMUIN(ISEA)=PMU0(JL)
!         ZWIND(ISEA)=SQRT(PUCFL(JL)*PUCFL(JL)+PVCFL(JL)*PVCFL(JL))
!         ZWIND(ISEA)=MAX(1.,ZWIND(ISEA))
!         ZSLOP(ISEA)=SQRT((0.003+0.00512*ZWIND(ISEA))/2.) 
!         ZF   (ISEA)=1.95*10**(-5.)*ZWIND(ISEA)**(2.55)
!      END IF
! 321  CONTINUE     

!      IF (ISEA.GT.0) THEN
!         CALL SEALBED ( 1     , ISEA  , ZMUIN, ZSLOP, ZWIND, ZF 
!     S                , ZALBSD, ZALBSP )
!      END IF   

      DO JSW=1,NSW
!      ISEA=0
        DO JL=KIDIA,KFDIA
          IF (.NOT.LDLAND(JL).AND. .NOT.LDSICE(JL)) THEN
!         ISEA=ISEA+1
!         ZALBP(JL,JSW)=ZALBSP(ISEA)
!         ZALBD(JL,JSW)=ZALBSD(ISEA)
! Morcrette-Janssen
!          ZALBD(JL,JSW)=RALBSEA
!          ZALPAR=0.052/(PMU0(JL)**1.5+0.065)
! Taylor et al.
            ZALBD(JL,JSW)=0.06
            ZALPAR=0.037/(1.1*PMU0(JL)**1.4+0.15)
            ZALBP(JL,JSW)=ZALPAR
          ENDIF


          ZALBD(JL,JSW)=MAX(ZALBD(JL,JSW),REPALB)
          ZALBP(JL,JSW)=MAX(ZALBP(JL,JSW),REPALB)
          PALBD(JL,JSW)=ZALBD(JL,JSW)
          PALBP(JL,JSW)=ZALBP(JL,JSW)

          PALB(JL)=PALB(JL)+RSUN(JSW)*PALBD(JL,JSW)
        ENDDO
      ENDDO
!     print *,' RADSRF after 323'
 

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADSRF
