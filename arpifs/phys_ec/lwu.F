      SUBROUTINE LWU ( KIDIA,KFDIA,KLON,KLEV,KAER,KMODE,KFLUX,KRAD
     &  ,  PAER,PCCO2,PDP,PPMB,PPSOL,PQOF,PTAVE,PVIEW,PWV
     &  ,  PABCU     )

!**** *LWU* - LONGWAVE EFFECTIVE ABSORBER AMOUNTS

!     PURPOSE.
!     --------
!           COMPUTES ABSORBER AMOUNTS INCLUDING PRESSURE AND
!           TEMPERATURE EFFECTS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! PAER   : (KLON,KLEV,5)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PCCO2  :                   ; CONCENTRATION IN CO2 (PA/PA)
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS (PA)
! PPMB   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PPSOL  : (KLON)            ; SURFACE PRESSURE
! PQOF   : (KLON,KLEV)       ; CONCENTRATION IN OZONE (PA/PA)
! PTAVE  : (KLON,KLEV)       ; TEMPERATURE
! PWV    : (KLON,KLEV)       ; SPECIFIC HUMIDITY PA/PA
! PVIEW  : (KLON)            ; COSECANT OF VIEWING ANGLE
!     ==== OUTPUTS ===
! PABCU  :(KLON,NUA,3*KLEV+1); EFFECTIVE ABSORBER AMOUNTS

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. COMPUTES THE PRESSURE AND TEMPERATURE WEIGHTED AMOUNTS OF
!     ABSORBERS.

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-07-14
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : RG
      USE YOEAER   , ONLY : RAER
      USE YOELW    , ONLY : NINT     ,NUA      ,NG1      ,NG1P1    ,
     &            AT       ,BT       ,OCT      ,RT1      ,TREF     ,
     &            RVGCO2   ,RVGH2O   ,RVGO3
      USE YOERDI   , ONLY : RCH4     ,RN2O     ,RCFC11   ,RCFC12
      USE YOERDU   , ONLY : R10E     ,REPSCO   ,REPSCQ

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PAER(KLON,KLEV,5), PDP(KLON,KLEV)
     &  ,  PPMB(KLON,KLEV+1), PPSOL(KLON), PQOF(KLON,KLEV)
     &  ,  PTAVE(KLON,KLEV), PVIEW(KLON),  PWV(KLON,KLEV)

      REAL PABCU(KLON,NUA,3*KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
      REAL ZABLY(KLON,NUA,3*KLEV+1), ZCUMP(KLON), ZCUMPT(KLON)
     &  ,  ZDST(KLON,KLEV+1), ZDUC(KLON, 3*KLEV+1)
     &  ,  ZEFFT(KLON)
      REAL ZPHIO(KLON),ZPSC2(KLON),ZPSC3(KLON),ZPSH1(KLON)
     &  ,  ZPSH2(KLON),ZPSH3(KLON),ZPSH4(KLON),ZPSH5(KLON)
     &  ,  ZPSH6(KLON),ZPSIO(KLON),ZTCON(KLON)
     &  ,  ZPHM6(KLON),ZPSM6(KLON),ZPHN6(KLON),ZPSN6(KLON)
      REAL ZSSIG(KLON,3*KLEV+1), ZTAVI(KLON)
     &  ,  ZUAER(KLON,NINT), ZXOZ(KLON), ZXWV(KLON)


!-----------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------



!-----------------------------------------------------------------------


!*         2.    PRESSURE OVER GAUSS SUB-LEVELS
!                ------------------------------


      DO JL = KIDIA,KFDIA
        ZSSIG(JL, 1 ) = PPMB(JL,1) * 100.
      ENDDO

      DO JK = 1 , KLEV
        JKJ=(JK-1)*NG1P1+1
        JKJR = JKJ
        JKJP = JKJ + NG1P1
        DO JL = KIDIA,KFDIA
          ZSSIG(JL,JKJP)=PPMB(JL,JK+1)* 100.
        ENDDO
        DO IG1=1,NG1
          JKJ=JKJ+1
          DO JL = KIDIA,KFDIA
            ZSSIG(JL,JKJ)= (ZSSIG(JL,JKJR)+ZSSIG(JL,JKJP))*0.5
     &       + RT1(IG1) * (ZSSIG(JL,JKJP) - ZSSIG(JL,JKJR)) * 0.5
          ENDDO
        ENDDO
      ENDDO

!-----------------------------------------------------------------------


!*         4.    PRESSURE THICKNESS AND MEAN PRESSURE OF SUB-LAYERS
!                --------------------------------------------------


      DO JKI=1,3*KLEV
        JKIP1=JKI+1
        DO JL = KIDIA,KFDIA
          ZABLY(JL,5,JKI)=(ZSSIG(JL,JKI)+ZSSIG(JL,JKIP1))*0.5
          ZABLY(JL,3,JKI)=(ZSSIG(JL,JKI)-ZSSIG(JL,JKIP1))
     &     /(10.*RG)
        ENDDO
      ENDDO

      DO JK = 1 , KLEV
        JKP1=JK+1
        IKL = KLEV+1 - JK
        DO JL = KIDIA,KFDIA
          ZXWV(JL) = MAX (PWV(JL,IKL) , REPSCQ )
          ZXOZ(JL) = MAX (PQOF(JL,IKL) / PDP(JL,IKL) , REPSCO )
        ENDDO
        JKJ=(JK-1)*NG1P1+1
        JKJPN=JKJ+NG1
        DO JKK=JKJ,JKJPN
          DO JL = KIDIA,KFDIA
            ZDPM = ZABLY(JL,3,JKK)
            ZUPM = ZABLY(JL,5,JKK)             * ZDPM / 101325.
            ZUPMCO2 = ( ZABLY(JL,5,JKK) + RVGCO2 ) * ZDPM / 101325.
            ZUPMH2O = ( ZABLY(JL,5,JKK) + RVGH2O ) * ZDPM / 101325.
            ZUPMO3  = ( ZABLY(JL,5,JKK) + RVGO3  ) * ZDPM / 101325.
            ZDUC(JL,JKK) = ZDPM
            ZABLY(JL,12,JKK) = ZXOZ(JL) * ZDPM
            ZABLY(JL,13,JKK) = ZXOZ(JL) * ZUPMO3
            ZU6 = ZXWV(JL) * ZUPM
            ZFPPW = 1.6078 * ZXWV(JL) / (1.+0.608*ZXWV(JL))
            ZABLY(JL,6,JKK) = ZXWV(JL) * ZUPMH2O
            ZABLY(JL,11,JKK) = ZU6 * ZFPPW
            ZABLY(JL,10,JKK) = ZU6 * (1.-ZFPPW)
            ZABLY(JL,9,JKK) = PCCO2 * ZUPMCO2
            ZABLY(JL,8,JKK) = PCCO2 * ZDPM
          ENDDO
        ENDDO
      ENDDO

!-----------------------------------------------------------------------


!*         5.    CUMULATIVE ABSORBER AMOUNTS FROM TOP OF ATMOSPHERE
!                --------------------------------------------------


      DO JA = 1, NUA
        DO JL = KIDIA,KFDIA
          PABCU(JL,JA,3*KLEV+1) = 0.
        ENDDO
      ENDDO

      DO JK = 1 , KLEV
        JJ=(JK-1)*NG1P1+1
        JJPN=JJ+NG1
        IKL=KLEV+1-JK


!*         5.1  CUMULATIVE AEROSOL AMOUNTS FROM TOP OF ATMOSPHERE
!               --------------------------------------------------
! --            NB: 'PAER' AEROSOLS ARE ENTERED FROM TOP TO BOTTOM


        JAE1=3*KLEV+1-JJ
        JAE2=3*KLEV+1-(JJ+1)
        JAE3=3*KLEV+1-JJPN
        DO JAE=1,5
          DO JL = KIDIA,KFDIA
            ZUAER(JL,JAE) = (RAER(JAE,1)*PAER(JL, JK ,1)
     &       +RAER(JAE,2)*PAER(JL, JK ,2)+RAER(JAE,3)*PAER(JL, JK ,3)
     &       +RAER(JAE,4)*PAER(JL, JK ,4)+RAER(JAE,5)*PAER(JL, JK ,5))
     &       /(ZDUC(JL,JAE1)+ZDUC(JL,JAE2)+ZDUC(JL,JAE3))
          ENDDO
        ENDDO



!*         5.2  INTRODUCES TEMPERATURE EFFECTS ON ABSORBER AMOUNTS
!               --------------------------------------------------


        DO JL = KIDIA,KFDIA
          ZTAVI(JL)=PTAVE(JL,IKL)
          ZTCON(JL)=EXP(6.08*(296./ZTAVI(JL)-1.))
          ZTX=ZTAVI(JL)-TREF
          ZTX2=ZTX*ZTX
          ZZABLY = ZABLY(JL,6,JAE1)+ZABLY(JL,6,JAE2)+ZABLY(JL,6,JAE3)
          ZUP=MIN( MAX( 0.5*R10E*LOG( ZZABLY ) + 5., 0.), 6.0)
          ZCAH1=AT(1,1)+ZUP*(AT(1,2)+ZUP*(AT(1,3)))
          ZCBH1=BT(1,1)+ZUP*(BT(1,2)+ZUP*(BT(1,3)))
          ZPSH1(JL)=EXP( ZCAH1 * ZTX + ZCBH1 * ZTX2 )
          ZCAH2=AT(2,1)+ZUP*(AT(2,2)+ZUP*(AT(2,3)))
          ZCBH2=BT(2,1)+ZUP*(BT(2,2)+ZUP*(BT(2,3)))
          ZPSH2(JL)=EXP( ZCAH2 * ZTX + ZCBH2 * ZTX2 )
          ZCAH3=AT(3,1)+ZUP*(AT(3,2)+ZUP*(AT(3,3)))
          ZCBH3=BT(3,1)+ZUP*(BT(3,2)+ZUP*(BT(3,3)))
          ZPSH3(JL)=EXP( ZCAH3 * ZTX + ZCBH3 * ZTX2 )
          ZCAH4=AT(4,1)+ZUP*(AT(4,2)+ZUP*(AT(4,3)))
          ZCBH4=BT(4,1)+ZUP*(BT(4,2)+ZUP*(BT(4,3)))
          ZPSH4(JL)=EXP( ZCAH4 * ZTX + ZCBH4 * ZTX2 )
          ZCAH5=AT(5,1)+ZUP*(AT(5,2)+ZUP*(AT(5,3)))
          ZCBH5=BT(5,1)+ZUP*(BT(5,2)+ZUP*(BT(5,3)))
          ZPSH5(JL)=EXP( ZCAH5 * ZTX + ZCBH5 * ZTX2 )
          ZCAH6=AT(6,1)+ZUP*(AT(6,2)+ZUP*(AT(6,3)))
          ZCBH6=BT(6,1)+ZUP*(BT(6,2)+ZUP*(BT(6,3)))
          ZPSH6(JL)=EXP( ZCAH6 * ZTX + ZCBH6 * ZTX2 )
          ZPHM6(JL)=EXP(-5.81E-4 * ZTX - 1.13E-6 * ZTX2 )
          ZPSM6(JL)=EXP(-5.57E-4 * ZTX - 3.30E-6 * ZTX2 )
          ZPHN6(JL)=EXP(-3.46E-5 * ZTX + 2.05E-7 * ZTX2 )
          ZPSN6(JL)=EXP( 3.70E-3 * ZTX - 2.30E-6 * ZTX2 )
        ENDDO

        DO JL = KIDIA,KFDIA
          ZTAVI(JL)=PTAVE(JL,IKL)
          ZTX=ZTAVI(JL)-TREF
          ZTX2=ZTX*ZTX
          ZZABLY = ZABLY(JL,9,JAE1)+ZABLY(JL,9,JAE2)+ZABLY(JL,9,JAE3)
          ZALUP = R10E * LOG ( ZZABLY )
          ZUP   = MAX( 0.0 , 5.0 + 0.5 * ZALUP )
          ZPSC2(JL) = (ZTAVI(JL)/TREF) ** ZUP
          ZCAC8=AT(8,1)+ZUP*(AT(8,2)+ZUP*(AT(8,3)))
          ZCBC8=BT(8,1)+ZUP*(BT(8,2)+ZUP*(BT(8,3)))
          ZPSC3(JL)=EXP( ZCAC8 * ZTX + ZCBC8 * ZTX2 )
          ZPHIO(JL) = EXP( OCT(1) * ZTX + OCT(2) * ZTX2)
          ZPSIO(JL) = EXP( 2.* (OCT(3)*ZTX+OCT(4)*ZTX2))
        ENDDO

        DO JKK=JJ,JJPN
          JC=3*KLEV+1-JKK
          JCP1=JC+1
          DO JL = KIDIA,KFDIA
            ZDIFF = PVIEW(JL)
            PABCU(JL,10,JC)=PABCU(JL,10,JCP1)
     &       +ZABLY(JL,10,JC)           *ZDIFF
            PABCU(JL,11,JC)=PABCU(JL,11,JCP1)
     &       +ZABLY(JL,11,JC)*ZTCON(JL)*ZDIFF

            PABCU(JL,12,JC)=PABCU(JL,12,JCP1)
     &       +ZABLY(JL,12,JC)*ZPHIO(JL)*ZDIFF
            PABCU(JL,13,JC)=PABCU(JL,13,JCP1)
     &       +ZABLY(JL,13,JC)*ZPSIO(JL)*ZDIFF

            PABCU(JL,7,JC)=PABCU(JL,7,JCP1)
     &       +ZABLY(JL,9,JC)*ZPSC2(JL)*ZDIFF
            PABCU(JL,8,JC)=PABCU(JL,8,JCP1)
     &       +ZABLY(JL,9,JC)*ZPSC3(JL)*ZDIFF
            PABCU(JL,9,JC)=PABCU(JL,9,JCP1)
     &       +ZABLY(JL,9,JC)*ZPSC3(JL)*ZDIFF

            PABCU(JL,1,JC)=PABCU(JL,1,JCP1)
     &       +ZABLY(JL,6,JC)*ZPSH1(JL)*ZDIFF
            PABCU(JL,2,JC)=PABCU(JL,2,JCP1)
     &       +ZABLY(JL,6,JC)*ZPSH2(JL)*ZDIFF
            PABCU(JL,3,JC)=PABCU(JL,3,JCP1)
     &       +ZABLY(JL,6,JC)*ZPSH5(JL)*ZDIFF
            PABCU(JL,4,JC)=PABCU(JL,4,JCP1)
     &       +ZABLY(JL,6,JC)*ZPSH3(JL)*ZDIFF
            PABCU(JL,5,JC)=PABCU(JL,5,JCP1)
     &       +ZABLY(JL,6,JC)*ZPSH4(JL)*ZDIFF
            PABCU(JL,6,JC)=PABCU(JL,6,JCP1)
     &       +ZABLY(JL,6,JC)*ZPSH6(JL)*ZDIFF

            PABCU(JL,14,JC)=PABCU(JL,14,JCP1)
     &       +ZUAER(JL,1)    *ZDUC(JL,JC)*ZDIFF
            PABCU(JL,15,JC)=PABCU(JL,15,JCP1)
     &       +ZUAER(JL,2)    *ZDUC(JL,JC)*ZDIFF
            PABCU(JL,16,JC)=PABCU(JL,16,JCP1)
     &       +ZUAER(JL,3)    *ZDUC(JL,JC)*ZDIFF
            PABCU(JL,17,JC)=PABCU(JL,17,JCP1)
     &       +ZUAER(JL,4)    *ZDUC(JL,JC)*ZDIFF
            PABCU(JL,18,JC)=PABCU(JL,18,JCP1)
     &       +ZUAER(JL,5)    *ZDUC(JL,JC)*ZDIFF

            PABCU(JL,19,JC)=PABCU(JL,19,JCP1)
     &       +ZABLY(JL,8,JC)*RCH4/PCCO2*ZPHM6(JL)*ZDIFF
            PABCU(JL,20,JC)=PABCU(JL,20,JCP1)
     &       +ZABLY(JL,9,JC)*RCH4/PCCO2*ZPSM6(JL)*ZDIFF
            PABCU(JL,21,JC)=PABCU(JL,21,JCP1)
     &       +ZABLY(JL,8,JC)*RN2O/PCCO2*ZPHN6(JL)*ZDIFF
            PABCU(JL,22,JC)=PABCU(JL,22,JCP1)
     &       +ZABLY(JL,9,JC)*RN2O/PCCO2*ZPSN6(JL)*ZDIFF

            PABCU(JL,23,JC)=PABCU(JL,23,JCP1)
     &       +ZABLY(JL,8,JC)*RCFC11/PCCO2         *ZDIFF
            PABCU(JL,24,JC)=PABCU(JL,24,JCP1)
     &       +ZABLY(JL,8,JC)*RCFC12/PCCO2         *ZDIFF
          ENDDO
        ENDDO

      ENDDO


      RETURN

!-----------------------------------------------------------------------
!                       FORMATS
!                       -------

 884  FORMAT (1X,F7.2,18F6.1,F7.2)
 886  FORMAT (1X,20I5)
 888  FORMAT (1X,13E9.2)
 890  FORMAT (1X,2I4,13F9.2)
 9100 FORMAT (1X,' LWU  END 100')
 9200 FORMAT (1X,' LWU  END 200')
 9300 FORMAT (1X,' LWU  END 300')
 9400 FORMAT (1X,' LWU  END 400')
 9401 FORMAT (1X,' LWU ',21F5.2)
 9404 FORMAT (1X,' LWU ',I3,9E13.7)
 9502 FORMAT (1X,' LWU ',6I5)
 9509 FORMAT (10(/,1X,32F4.0))
 9510 FORMAT (1X,' LWU  END 510')
 9511 FORMAT (1X,' LWU ZUAER ',5E13.7)
 9521 FORMAT (1X,' LWU  END 521',I3,4E13.7)
 9522 FORMAT (1X,' LWU  END 522')
 9529 FORMAT (1X,' LWU  END 529')

      END SUBROUTINE LWU
