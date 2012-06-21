      SUBROUTINE INRESS2

!**** *INRESS2*

!     PURPOSE.
!     --------

!      Initialisation of a restart in the stratosphere

!**   INTERFACE.
!     ----------

!     CALL INRESS2

!     METHOD.
!     -------

!      The climatology fields are read on unit Alti.Parm
!             (Wind H2O temperature and O3)
!      The starting situation is read on unit Restart.Tropo
!      It is supposed to have the same vertical levels, but the fields have
!         been coarsly extrapolated above a critical level *XPCRIT*.
!      The climatology of O3 is added.
!      The climatology of wind temperature and H20 is introduced above *XPCRIT*
!        (with a vertically dependent weighting).
!      Finally the fields are written on unit Restart.Strato.

!     EXTERNALS.
!     ----------

!     FAITOU
!     CHIEN
!     FACIES
!     FADIES
!     FANDAR
!     FACILE
!     REESPESM
!     SPEREESM
!     SPEUVSM
!     UVSPESM
!     FAIENC
!     LFILAF
!     FAIRME

!     AUTHORS.
!     --------

!         M. DEQUE  JAN 95 .
!        Modified : 95-12-22 M.Hamrud    Change of ZPR etc. layout
!        Modified : 96-06-13 M. Deque    reordering of spectral arrays
!        98-03-17: R. EL KHATIB : SPREORD
!        Modified : 98-02-13 M. Deque    adding ice in the soil and NDGSA>0
!        Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN',
!           'CALL SPEREESM' and 'CALL SPEUVSM' (assumed to be F).
!         - The climatology read is still assumed to have poles.
!         - Write poles on FA files is still made.



      USE YOMCLS   , ONLY : XPCRIT
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEV    ,NSMAX    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NQUAD
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,NSTAGP   ,VALH     ,
     &            VBH      ,NSTTYP   ,NHTYP    ,NBDYSZ   ,RMUCEN   ,
     &            RLOCEN   ,RSTRET   ,VP00
      USE YOMLAP   , ONLY : NSPINDX

      IMPLICIT LOGICAL(L)

      PARAMETER (JPNCS=5,JPNCP=13,JPLDAT=11)

!     JPNCS : Number of fields in the stratospheric climatology
!     JPNCP : Number of surface fields in the restart
!     JPLDAT: Dimension of the array *IDATEF*

      REAL ZPS((NDGL+2)*NDLON),ZUS((NDGL+2)*NDLON),ZVS((NDGL+2)*NDLON)
     &     ,ZSRI(NSEFRE),ZSUI(NSEFRE),ZSVI(NSEFRE)
     &     ,ZSR(NSPEC2),ZSU(NSPEC2),ZSV(NSPEC2)
     &     ,ZPR(NBDYSZ)
     &     ,ZPU(NBDYSZ),ZPV(NBDYSZ)
     &     ,ZALPHA(0:NFLEV)
      INTEGER IDATEF(JPLDAT)
      CHARACTER CLPREF*4,CLPRER(JPNCP)*4

      CHARACTER CLSTTO*7,CLSTTF*6,CLNOMR*14,CLNOMT*14,CLNOMS*14
      CHARACTER CLSUFS(JPNCS)*20,CLCADT*16,CLCADS*16,CLCADR*16
      CHARACTER CLSUFR(JPNCP+5)*20


!     ------------------------------------------------------------------
!*
!     1. SET FA VALUES.
!        --------------

      IF(NDGSA.LT.0)THEN
        CALL ABOR1('ERROR: NDGSA<0 IN INRESS2 ; USE LSLAG=.F.')
      ENDIF
      ZO3MIN=1.E-9
      IREP=0
      INBARI=0
      LLGARD=.TRUE.

!     Arpege file :  Field identifiers

      CLPREF='S'

      CLSUFS(1)='U-WIND'
      CLSUFS(2)='V-WIND'
      CLSUFS(3)='TEMPERATURE'
      CLSUFS(4)='WATER'
      CLSUFS(5)='OZONE'

      CLPRER(1)='SURF'
      CLPRER(2)='SPEC'
      CLPRER(3)='SURF'
      CLPRER(4)='SURF'
      CLPRER(5)='PROF'
      CLPRER(6)='PROF'
      CLPRER(7)='SURF'
      CLPRER(8)='SURF'
      CLPRER(9)='SURF'
      CLPRER(10)='SURF'
      CLPRER(11)='LEV3'
      CLPRER(12)='LEV4'
      CLPRER(13)='PROF'

      CLSUFR(1)='PRESSION'
      CLSUFR(2)='SURFGEOPOTEN'
      CLSUFR(3)='TEMPERATURE'
      CLSUFR(4)='RESERV.EAU'
      CLSUFR(5)='TEMPERATURE'
      CLSUFR(6)='RESERV.EAU'
      CLSUFR(7)='RESERV.NEIGE'
      CLSUFR(8)='RESERV.INTER'
      CLSUFR(9)='ALBEDO NEIGE'
      CLSUFR(10)='DENSIT.NEIGE'
      CLSUFR(11)='TEMPERATURE'
      CLSUFR(12)='TEMPERATURE'
      CLSUFR(13)='RESERV.GLACE'

      CLSUFR(JPNCP+1)='FONC.COURANT'
      CLSUFR(JPNCP+2)='POT.VITESSE'
      CLSUFR(JPNCP+3)='TEMPERATURE'
      CLSUFR(JPNCP+4)='HUMI.SPECIFI'
      CLSUFR(JPNCP+5)='SCALAIRE.001'

!     Opening Arpege files.

      LLNOMM=.TRUE.
      CLSTTO='OLD'
      CLSTTF='KEEP'
      LLERFA=.TRUE.
      LLIMST=.TRUE.
      INIMES=1
      INBARP=NFLEV*5+JPNCP
      IINF=0
      ZEPS=1.E-10

      INUMES=20
      CLNOMS='Alti.Parm'
      CLCADS='Clim.strato'
      CALL FAITOU (IREP,INUMES,LLNOMM,CLNOMS,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLCADS)
      CALL CHIEN(CLCADS,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &            ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &            ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &            ,ZEPS,LLFICP,NULOUT)

      INUMET=21
      CLNOMT='Restart.tropo'
      CLCADT='Arpege.tropo'
      CALL FAITOU (IREP,INUMET,LLNOMM,CLNOMT,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLCADT)
      CALL CHIEN(CLCADT,NSTTYP,RMUCEN,RLOCEN,RSTRET
     &            ,NSMAX,NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV
     &            ,VP00,VALH,VBH,NQUAD,IINF,NDGSA,NDGEN
     &            ,ZEPS,LLFICP,NULOUT)
      CALL FADIES (IREP,INUMET,IDATEF)

      CLSTTO='NEW'
      INUMER=22
      CLNOMR='Restart.strato'
      CLCADR=CLCADT
      CALL FAITOU (IREP,INUMER,LLNOMM,CLNOMR,CLSTTO,LLERFA,LLIMST,
     &             INIMES,INBARP,INBARI,CLCADR)
      CALL FANDAR (IREP,INUMER,IDATEF)

!     ZALPHA : WEIGHT OF THE TROPOSPHERIC RESTART VALUE (AFTER EXTRAPOLATION)
!              THE STRATOSPHERIC CLIMATOLOGY IS WEIGHTED BY 1-ZALPHA

      ZALPHA(0)=0.
      DO JL=1,NFLEV
        ZALPHA(JL)=MIN(1.,VP00*(VALH(JL-1)+VALH(JL)
     &   +VBH(JL-1)+VBH(JL))*.5/XPCRIT)
      ENDDO

!     ------------------------------------------------------------------
!*
!     2  SURFACE FIELDS.
!        ---------------


!     FOR THESE FIELDS THERE ARE NO NEED OF INTERPOLATION

      INIV0=0
      DO JV=1,2
        CALL FACILE (IREP,INUMET,CLPRER(JV),INIV0,CLSUFR(JV),
     &   ZSRI,.TRUE.)
        CALL FAIENC (IREP,INUMER,CLPRER(JV),INIV0,CLSUFR(JV),
     &   ZSRI,.TRUE.)
      ENDDO
      DO JV=3,JPNCP
        CALL FACILE (IREP,INUMET,CLPRER(JV),INIV0,CLSUFR(JV),
     &   ZPS,.FALSE.)
        CALL FAIENC (IREP,INUMER,CLPRER(JV),INIV0,CLSUFR(JV),
     &   ZPS,.FALSE.)
      ENDDO

!     ------------------------------------------------------------------
!*
!     3. OZONE.
!        ------


      DO JL=1,NFLEV
        CALL FACILE (IREP,INUMES,CLPREF,JL,CLSUFS(5),
     &   ZPS,.FALSE.)

!     CLIMATOLOGICAL VALUES ARE TAKEN FOR THIS FIELD

        INDIK=NLOEN(1)*NDGSA
        DO JK=NDGSA,NDGEN
          DO JI=1,NLOEN(JK)
            INDIK=INDIK+1
            ZPR(JI+NSTAGP(JK))=MAX(ZO3MIN,ZPS(INDIK))
          ENDDO
        ENDDO
        CALL REESPESM(1,1,ZSR,ZPR)
        DO JSP=1,NSEFRE
          ZSRI(JSP)=ZSR(NSPINDX(JSP))
        ENDDO
        CALL FAIENC (IREP,INUMER,CLPREF,JL,CLSUFR(JPNCP+5),
     &   ZSRI,.TRUE.)
      ENDDO

!     ------------------------------------------------------------------
!*
!     4. TEMPERATURE.
!        ------------


      DO JL=1,NFLEV
        CALL FACILE (IREP,INUMET,CLPREF,JL,CLSUFR(JPNCP+3),
     &   ZSRI,.TRUE.)
        CALL SPREORD(1,ZSRI,ZSR,.TRUE.)
        CALL SPEREESM(1,1,ZSR,ZPR)
        CALL FACILE (IREP,INUMES,CLPREF,JL,CLSUFS(3),
     &   ZPS,.FALSE.)
        INDIK=0
        DO JK=NDGSA,NDGEN
          DO JI=1,NLOEN(JK)
            INDIK=INDIK+1
            ZPR(JI+NSTAGP(JK))=ZALPHA(JL)*ZPR(JI+NSTAGP(JK))
     &       +(1.-ZALPHA(JL))*ZPS(INDIK+NLOEN(1)*NDGSA)
          ENDDO
        ENDDO
        IPDG=INDIK
        CALL REESPESM(1,1,ZSR,ZPR)
        DO JSP=1,NSEFRE
          ZSRI(JSP)=ZSR(NSPINDX(JSP))
        ENDDO
        CALL FAIENC (IREP,INUMER,CLPREF,JL,CLSUFR(JPNCP+3),
     &   ZSRI,.TRUE.)
      ENDDO

!     ------------------------------------------------------------------
!*
!     5. VELOCITY.
!        ---------

      DO JL=1,NFLEV
        CALL FACILE (IREP,INUMET,CLPREF,JL,CLSUFR(JPNCP+1),
     &   ZSUI,.TRUE.)
        CALL SPREORD(1,ZSUI,ZSU,.TRUE.)
        CALL FACILE (IREP,INUMET,CLPREF,JL,CLSUFR(JPNCP+2),
     &   ZSVI,.TRUE.)
        CALL SPREORD(1,ZSVI,ZSV,.TRUE.)
        CALL SPEUVSM(ZSU,ZSV,ZPU,ZPV,1,1,2)
        CALL FACILE (IREP,INUMES,CLPREF,JL,CLSUFS(1),
     &   ZUS,.FALSE.)
        CALL FACILE (IREP,INUMES,CLPREF,JL,CLSUFS(2),
     &   ZVS,.FALSE.)
        INDIK=0
        DO JK=NDGSA,NDGEN
          DO JI=1,NLOEN(JK)
            INDIK=INDIK+1
            ZPU(JI+NSTAGP(JK))=ZALPHA(JL)*ZPU(JI+NSTAGP(JK))
     &       +(1.-ZALPHA(JL))*ZUS(INDIK+NLOEN(1)*NDGSA)
            ZPV(JI+NSTAGP(JK))=ZALPHA(JL)*ZPV(JI+NSTAGP(JK))
     &       +(1.-ZALPHA(JL))*ZVS(INDIK+NLOEN(1)*NDGSA)
          ENDDO
        ENDDO
        CALL UVSPESM(ZSU,ZSV,ZPU,ZPV,1,1,2)
        DO JSP=1,NSEFRE
          ZSUI(JSP)=ZSU(NSPINDX(JSP))
          ZSVI(JSP)=ZSV(NSPINDX(JSP))
        ENDDO
        CALL FAIENC (IREP,INUMER,CLPREF,JL,CLSUFR(JPNCP+1),
     &   ZSUI,.TRUE.)
        CALL FAIENC (IREP,INUMER,CLPREF,JL,CLSUFR(JPNCP+2),
     &   ZSVI,.TRUE.)
      ENDDO

!     ------------------------------------------------------------------
!*
!     6. MOISTURE.
!        ---------


      DO JL=1,NFLEV
        CALL FACILE (IREP,INUMET,CLPREF,JL,CLSUFR(JPNCP+4),
     &   ZSRI,.TRUE.)
        CALL SPREORD(1,ZSRI,ZSR,.TRUE.)
        CALL SPEREESM(1,1,ZSR,ZPR)
        CALL FACILE (IREP,INUMES,CLPREF,JL,CLSUFS(4),
     &   ZPS,.FALSE.)
        INDIK=0
        DO JK=NDGSA,NDGEN
          DO JI=1,NLOEN(JK)
            INDIK=INDIK+1
            ZPR(JI+NSTAGP(JK))=ZALPHA(JL)**2*ZPR(JI+NSTAGP(JK))
     &       +(1.-ZALPHA(JL)**2)*ZPS(INDIK+NLOEN(1)*NDGSA)
          ENDDO
        ENDDO
        DO JSP=1,NSEFRE
          ZSRI(JSP)=ZSR(NSPINDX(JSP))
        ENDDO
        CALL REESPESM(1,1,ZSR,ZPR)
        CALL FAIENC (IREP,INUMER,CLPREF,JL,CLSUFR(JPNCP+4),
     &   ZSRI,.TRUE.)
      ENDDO

      CALL LFILAF (IREP,INUMET,.TRUE.)
      CALL LFILAF (IREP,INUMER,.TRUE.)
      CALL FAIRME (IREP,INUMES,CLSTTF)
      CALL FAIRME (IREP,INUMET,CLSTTF)
      CALL FAIRME (IREP,INUMER,CLSTTF)

      RETURN
      END SUBROUTINE INRESS2
