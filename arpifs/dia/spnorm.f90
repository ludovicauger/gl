      SUBROUTINE SPNORM(KINDPP)

      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NFAUX    ,NFD2D    ,NFC2D    ,NFLSUR   ,NFPP3M   ,
     &            NSMAX    ,NUMP
      USE YOMLAP   , ONLY : RLAPDI   ,RLAPIN
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPSV     ,SPSP     ,SPOR
      USE YOMCT0   , ONLY : NSTOP    ,NSPPR    ,NPROC    ,LNHDYN   ,
     &            LREFOUT  ,LREFGEN
      USE YOMCT3   , ONLY : NSTEP
      USE YOMLUN   , ONLY : NULOUT   ,NULERR   ,NULREF
      USE YOMPPC   , ONLY : NOPLEV
      USE YOMSPNRM , ONLY : AVNRMSP  ,AVNRMVOR ,AVNRMDIV ,AVNRMT   ,
     &            AVNRMQ   ,AVNRMKE  ,AVNRMSPD ,AVNRMSVD
      USE YOMMP    , ONLY : MYPROC   ,NPSP

#ifdef DOC

!**** *SPNORM* - Compute norms in spectral space

!     Purpose.
!     --------
!        Compute the norm in spectral space for all levels and
!        variables.

!**   Interface.
!     ----------
!        *CALL* *SPNORM(KINDPP)

!        Explicit arguments :
!        --------------------

!        KINDPP     0 IF INTEGRATION, 1 IF POST-PROCESSING.    (INPUT)

!        Implicit arguments :  The spectral arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls SPNORMBL, SPNORMBE and PRTSPNO.
!      Called by CNT4 and many other routines.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-17
!        MPP Group: 95-10-01 Support for Distributed Memory version
!        L Isaksen: 97-02-02 Merge with message passing version
!        G Mozdzynski: 97-10-01 Support reference output generation
!                               and checking
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL ZNVOR(NFLEVL,NUMP)
      REAL ZMVOR(NFLEVL,NUMP)
      REAL ZNVORG(NFLEVG,0:NSMAX)
      REAL ZMVORG(NFLEVG,0:NSMAX)
      REAL ZVORNORM(NFLEVG)

      REAL ZNDIV(NFLEVL,NUMP)
      REAL ZMDIV(NFLEVL,NUMP)
      REAL ZNDIVG(NFLEVG,0:NSMAX)
      REAL ZMDIVG(NFLEVG,0:NSMAX)
      REAL ZDIVNORM(NFLEVG)

      REAL ZNKE(NFLEVL,NUMP)
      REAL ZMKE(NFLEVL,NUMP)
      REAL ZNKEG(NFLEVG,0:NSMAX)
      REAL ZMKEG(NFLEVG,0:NSMAX)
      REAL ZKENORM(NFLEVG)

      REAL ZNTHE(NFLEVL,NUMP,NFTHER)
      REAL ZMTHE(NFLEVL,NUMP,NFTHER)
      REAL ZNTHEG(NFLEVG,0:NSMAX,NFTHER)
      REAL ZMTHEG(NFLEVG,0:NSMAX,NFTHER)
      REAL ZTHENORM(NFLEVG,NFTHER)
      REAL ZTHEAVE(NFTHER)

      REAL ZNPAS(NFLEVL,NUMP,NFPASS)
      REAL ZMPAS(NFLEVL,NUMP,NFPASS)
      REAL ZNPASG(NFLEVG,0:NSMAX,NFPASS)
      REAL ZMPASG(NFLEVG,0:NSMAX,NFPASS)
      REAL ZPASNORM(NFLEVG,NFPASS)
      REAL ZPASAVE(NFPASS)

      REAL ZNSP(NUMP)
      REAL ZMSP(NUMP)
      REAL ZNSPG(0:NSMAX)
      REAL ZMSPG(0:NSMAX)

      REAL ZNSPOR(NUMP)
      REAL ZMSPOR(NUMP)
      REAL ZNSPORG(0:NSMAX)
      REAL ZMSPORG(0:NSMAX)
      REAL ZSPORNORM, ZSPORAVE

      REAL ZNAUX(NFLEVL,NUMP,NFPP3M)
      REAL ZMAUX(NFLEVL,NUMP,NFPP3M)
      REAL ZNAUXG(NFLEVG,0:NSMAX,NFPP3M)
      REAL ZMAUXG(NFLEVG,0:NSMAX,NFPP3M)
      REAL ZAUXNORM(NFLEVG,NFPP3M)
      REAL ZAUXAVE(NFPP3M)

      REAL ZNTHEDE(NFLEVL,NUMP,NFTHER)
      REAL ZMTHEDE(NFLEVL,NUMP,NFTHER)
      REAL ZNTHEDEG(NFLEVG,0:NSMAX,NFTHER)
      REAL ZMTHEDEG(NFLEVG,0:NSMAX,NFTHER)
      REAL ZNSPDE(NUMP)
      REAL ZMSPDE(NUMP)
      REAL ZNSPDEG(0:NSMAX)
      REAL ZMSPDEG(0:NSMAX)

      REAL ZMET1(0:NSMAX)
      REAL ZMETDER(0:NSMAX)
      REAL ZMETKE(0:NSMAX)

      CHARACTER*4 CLVAR
      CHARACTER*12 CNAME
      CHARACTER*130 CDUMMY

      LOGICAL LLEXIST

!     Orography norms are only calculated once and then saved

      SAVE LLCOROG
      DATA LLCOROG /.TRUE./
      SAVE ZSPORNORM, ZSPORAVE

!     ------------------------------------------------------------------

!*       1.    Initialisations.
!              ----------------
      CALL GSTATS(12,0)
!     Determine level of output diagnostics

      LLPRTAV=NSPPR.GE.0
      LLPRTLV=NSPPR.GE.1
      LLPRTAL=NSPPR.GE.2
      IF (LLPRTAL) LLCOROG=.TRUE.

!  ZNxxx and ZNxxxG are only available if nproc.eq.1.and.nsppr.ge.2

      DO  JN=0,NSMAX
        ZMET1  (JN)=1.
        ZMETDER(JN)=-RLAPDI(JN)
        ZMETKE( JN)=-RLAPIN(JN)
      ENDDO

      IF (KINDPP.EQ.0) THEN
        ILEVX=NFLEVL
        ILEVXG=NFLEVG
      ELSEIF (KINDPP.EQ.1) THEN
        IF (NOPLEV.EQ.0) THEN
          WRITE (NULERR,*) 'NOPLEV=0'
          CALL ABOR1('SPNORM: ABOR1 CALLED')
        ELSE
          ILEVX=MIN(NFLEVL,NOPLEV)
          ILEVXG=MIN(NFLEVG,NOPLEV)
        ENDIF
      ENDIF
      IAUXVAR=MIN((1-KINDPP)*NFAUX+KINDPP*NFPP3M,NFPP3M)

!     ------------------------------------------------------------------

!*       2.    COMPUTE SPECTRUMS.
!              ------------------

!*       2.1  COMPUTE NORMS OF BASIC FIELDS

      CALL SPNORMBL(SPVOR,ZNVOR,ZMVOR,ILEVX,ZMET1,NFLEVL,NFLSUR)
      CALL SPNORMBL(SPDIV,ZNDIV,ZMDIV,ILEVX,ZMET1,NFLEVL,NFLSUR)
      CALL SPNORMBE(SPVOR,SPDIV,ZNKE,ZMKE,ILEVX,ZMETKE,NFLEVL,NFLSUR)

      DO JVAR=1,NFTHER
        CALL SPNORMBL(SPHV(1,1,JVAR),ZNTHE(1,1,JVAR),ZMTHE(1,1,JVAR),
     &                ILEVX,ZMET1,NFLEVL,NFLSUR)
      ENDDO

      DO JVAR=1,NFPASS
        CALL SPNORMBL(SPSV(1,1,JVAR),ZNPAS(1,1,JVAR),ZMPAS(1,1,JVAR),
     &                ILEVX,ZMET1,NFLEVL,NFLSUR)
      ENDDO

      IF(NFD2D.GT.0.AND.NPSP.EQ.1)THEN
        CALL SPNORMBL(SPSP,ZNSP,ZMSP,1,ZMET1,1,1)
      ENDIF

      IF(NFC2D.GT.0.AND.NPSP.EQ.1.AND.LLCOROG)THEN
        CALL SPNORMBL(SPOR,ZNSPOR,ZMSPOR,1,ZMET1,1,1)
      ENDIF

      DO JVAR=1,IAUXVAR
        CALL SPNORMBL(SPAUX(1,1,JVAR),ZNAUX(1,1,JVAR),ZMAUX(1,1,JVAR),
     &                ILEVX,ZMET1,NFLEVL,NFLSUR)
      ENDDO

!*       2.2.  COMPUTE NORMS OF DERIVATIVES IN SPECTRAL SPACE.

      IF(LLPRTAL) THEN
        DO JVAR=1,NFTHER
          CALL SPNORMBL(SPHV(1,1,JVAR),ZNTHEDE(1,1,JVAR),
     &                  ZMTHEDE(1,1,JVAR),ILEVX,ZMETDER,NFLEVL,NFLSUR)
        ENDDO

        IF(NFD2D.GT.0.AND.NPSP.EQ.1)THEN
          CALL SPNORMBL(SPSP,ZNSPDE,ZMSPDE,1,ZMETDER,1,1)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       3.    Gather all local contributions on PE1 (Message Passing)
!              -------------------------------------------------------

      CALL GSTATS(12,2)
      CALL GSTATS(56,0)
      CALL COMMSPNORM(IAUXVAR,LLPRTAL,LLCOROG,
     &                ZNVOR  ,ZNVORG  ,ZMVOR  ,ZMVORG,
     &                ZNDIV  ,ZNDIVG  ,ZMDIV  ,ZMDIVG,
     &                ZNKE   ,ZNKEG   ,ZMKE   ,ZMKEG,
     &                ZNTHE  ,ZNTHEG  ,ZMTHE  ,ZMTHEG,
     &                ZNPAS  ,ZNPASG  ,ZMPAS  ,ZMPASG,
     &                ZNSP   ,ZNSPG   ,ZMSP   ,ZMSPG,
     &                ZNSPOR ,ZNSPORG ,ZMSPOR ,ZMSPORG,
     &                ZNAUX  ,ZNAUXG  ,ZMAUX  ,ZMAUXG,
     &                ZNTHEDE,ZNTHEDEG,ZMTHEDE,ZMTHEDEG,
     &                ZNSPDE ,ZNSPDEG ,ZMSPDE ,ZMSPDEG)
      CALL GSTATS(56,1)
      CALL GSTATS(12,3)

!     ------------------------------------------------------------------

!*       4.    Print out spectral norms on PE1
!              -------------------------------

      IF (MYPROC.EQ.1) THEN
        CALL SPNORMAVE(ZMVORG,NFLEVG,ILEVXG,.FALSE.,ZVORNORM,ZVORAVE)
        CALL SPNORMAVE(ZMDIVG,NFLEVG,ILEVXG,.FALSE.,ZDIVNORM,ZDIVAVE)
        CALL SPNORMAVE(ZMKEG,NFLEVG,ILEVXG,.TRUE.,ZKENORM,ZKEAVE)

        DO JVAR=1,NFTHER
          CALL SPNORMAVE(ZMTHEG(1,0,JVAR),NFLEVG,ILEVXG,.FALSE.,
     &                   ZTHENORM(1,JVAR),ZTHEAVE(JVAR))
        ENDDO

        DO JVAR=1,NFPASS
          CALL SPNORMAVE(ZMPASG(1,0,JVAR),NFLEVG,ILEVXG,.FALSE.,
     &                   ZPASNORM(1,JVAR),ZPASAVE(JVAR))
        ENDDO

        IF(NFD2D.GT.0)THEN
          CALL SPNORMAVE(ZMSPG,1,1,.FALSE.,ZSPNORM,ZSPAVE)
        ELSE
          ZSPNORM=-.9999999
          ZSPAVE =-.9999999
        ENDIF

        IF(LLCOROG)THEN
          IF(NFC2D.GT.0)THEN
            CALL SPNORMAVE(ZMSPORG,1,1,.FALSE.,ZSPORNORM,ZSPORAVE)
          ELSE
            ZSPORNORM=-.9999999
            ZSPORAVE =-.9999999
          ENDIF
        ENDIF

        DO JVAR=1,IAUXVAR
          CALL SPNORMAVE(ZMAUXG(1,0,JVAR),NFLEVG,ILEVXG,.FALSE.,
     &                   ZAUXNORM(1,JVAR),ZAUXAVE(JVAR))
        ENDDO

!*       4.4  STORE AWAY COMPUTED AVERAGE NORMS

        IF(KINDPP.EQ.0)THEN
          I1=MIN(1,NFTHER)
          I2=MIN(2,NFTHER)
          I3=MIN(3,NFTHER)
          I4=MIN(4,NFTHER)
          AVNRMSP =ZSPNORM
          AVNRMVOR=ZVORAVE
          AVNRMDIV=ZDIVAVE
          AVNRMKE =ZKEAVE
          IF (NFTHER.GT.0) THEN
            AVNRMT  =ZTHEAVE(I1)
            AVNRMQ  =ZTHEAVE(I2)
            IF(LNHDYN) THEN
              AVNRMSPD=ZTHEAVE(I3)
              AVNRMSVD=ZTHEAVE(I4)
            ENDIF
          ENDIF
        ENDIF

!     ------------------------------------------------------------------

!*       3.    Print Global Averages.
!              ----------------------

        IF(LLPRTAV) THEN
          IF (KINDPP.EQ.1) THEN
            WRITE(NULOUT,'(1(1X,2A,1X,E21.15))') 'SPECTRAL NORMS - ',
     &       '     MSL PRESSURE ',ZSPNORM
          ELSEIF (KINDPP.EQ.0) THEN
            IF (LLCOROG) THEN
              WRITE(NULOUT,'(1X,A,2(1X,A,1X,E21.15))')
     &         'SPECTRAL NORMS - ',
     &         ' SURFACE PRESSURE ',ZSPNORM,
     &         '    OROGRAPHY     ',ZSPORNORM
            ELSE
              WRITE(NULOUT,'(1(1X,2A,1X,E21.15))') 'SPECTRAL NORMS - ',
     &         ' SURFACE PRESSURE ',ZSPNORM
            ENDIF
          ENDIF
          IF(NFTHER.GE.2) THEN
            IF (LLCOROG) THEN
              WRITE(NULOUT,'(6(1X,A))') 'LEV'
     &         ,'    VORTICITY        ', '    DIVERGENCE       '
     &         ,'   TEMPERATURE       ', '    HUMIDITY         '
     &         ,'   KINETIC ENERGY    '
            ENDIF
            WRITE(NULOUT,'(1X,A,5(1X,E21.15))')
     &                      'AVE',ZVORAVE,ZDIVAVE
     &                      ,ZTHEAVE(1),ZTHEAVE(2),ZKEAVE
          ELSEIF (NFTHER.EQ.1) THEN
            IF (LLCOROG) THEN
              WRITE(NULOUT,'(5(1X,A))') 'LEV'
     &         ,'    VORTICITY        '
     &         ,'    DIVERGENCE       '
     &         ,'   TEMPERATURE       '
     &         ,'   KINETIC ENERGY    '
            ENDIF
            WRITE(NULOUT,'(1X,A,4(1X,E21.15))')
     &                    'AVE',ZVORAVE,ZDIVAVE
     &                    ,ZTHEAVE(1),ZKEAVE
          ELSE
            IF (LLCOROG) THEN
              WRITE(NULOUT,'(5(1X,A))') 'LEV'
     &         ,'    VORTICITY        '
     &         ,'    DIVERGENCE       '
     &         ,'   KINETIC ENERGY    '
            ENDIF
            WRITE(NULOUT,'(1X,A,4(1X,E21.15))')
     &                    'AVE',ZVORAVE,ZDIVAVE
     &                    ,ZKEAVE
          ENDIF
        ENDIF
        IF(LLPRTLV) THEN
          I1=MIN(1,NFTHER)
          I2=MIN(2,NFTHER)
          DO JLEV=1,ILEVXG
            IF (NFTHER.GT.0) THEN
              WRITE(NULOUT,'(1X,I3,5(1X,E21.15))')JLEV
     &              ,ZVORNORM(JLEV),ZDIVNORM(JLEV)
     &              ,ZTHENORM(JLEV,I1),ZTHENORM(JLEV,I2),ZKENORM(JLEV)
            ELSE
              WRITE(NULOUT,'(1X,I3,5(1X,E21.15))')JLEV
     &              ,ZVORNORM(JLEV),ZDIVNORM(JLEV),ZKENORM(JLEV)
            ENDIF
          ENDDO
        ENDIF
        IF (KINDPP.EQ.1) THEN
          IF(LLPRTAV.AND.NFPP3M.GT.0) THEN
            WRITE(NULOUT,'(4(1X,A))') 'LEV','  GEOPOTENTIAL       '
     &           ,' RELATIVE HUMIDITY   ',' VERTICAL VELOCITY   '
            I1=MIN(1,NFPP3M)
            I2=MIN(2,NFPP3M)
            I3=MIN(3,NFPP3M)
            WRITE(NULOUT,'(1X,A,3(1X,E21.15))')
     &       'AVE',ZAUXAVE(I1),ZAUXAVE(I2),ZAUXAVE(I3)
          ENDIF
          IF(LLPRTLV.AND.NFPP3M.GT.0) THEN
            DO JLEV=1,ILEVXG
              WRITE(NULOUT,'(1X,I3,3(1X,E21.15))')
     &        JLEV,ZAUXNORM(JLEV,I1),ZAUXNORM(JLEV,I2)
     &           ,ZAUXNORM(JLEV,I3)
            ENDDO
          ENDIF
        ENDIF

        IF (NFPASS.NE.0) THEN
          IF(LLPRTAV) THEN
            WRITE(NULOUT,'(1X,A,5(1X,A,I2,A))') 'LEV'
     &       ,(' SCALAR VAR.   ',JJ,'    ',JJ=1,NFPASS)
            WRITE(NULOUT,'(1X,A,5(1X,E21.15))') 'AVE'
     &       ,(ZPASAVE(JJ),JJ=1,NFPASS)
          ENDIF
          IF(LLPRTLV) THEN
            DO JLEV=1,ILEVXG
              WRITE(NULOUT,'(1X,I3,5(1X,E21.15))')JLEV
     &         ,(ZPASNORM(JLEV,JJ),JJ=1,NFPASS)
            ENDDO
          ENDIF
        ENDIF

        IF(LNHDYN) THEN
          I3=MIN(3,NFTHER)
          I4=MIN(4,NFTHER)
          IF(LLPRTAV) THEN
            WRITE(NULOUT,'(3(1X,A))') 'LEV','  PRESS DEPARTURE    '
     &                                     ,'  VERT  DIVERGENCE   '
            WRITE(NULOUT,'(1X,A,2(1X,E21.15))')
     &       'AVE',ZTHEAVE(I3),ZTHEAVE(I4)
          ENDIF
          IF(LLPRTLV) THEN
            DO JLEV=1,ILEVXG
              WRITE(NULOUT,'(1X,I3,2(1X,E21.15))')JLEV
     &         ,ZTHENORM(JLEV,I3),ZTHENORM(JLEV,I4)
            ENDDO
          ENDIF
        ENDIF

!     ------------------------------------------------------------------

!*       4.    Generate reference output
!              -------------------------

        IF( LREFGEN .AND. NSTEP.EQ.NSTOP .AND. KINDPP.EQ.0 )THEN
          WRITE(CNAME,'("ref_",I3.3,"_",I4.4)')NSMAX,NSTOP
          OPEN(NULREF,FILE=CNAME)
          WRITE(NULREF,'(1(1X,2A,1X,E21.15))') 'SPECTRAL NORMS - ',
     &      ' SURFACE PRESSURE ',ZSPNORM
          IF(NFTHER.GE.2) THEN
            WRITE(NULREF,'(6(1X,A))') 'LEV'
     &        ,'    VORTICITY        ', '    DIVERGENCE       '
     &        ,'   TEMPERATURE       ', '    HUMIDITY         '
     &        ,'   KINETIC ENERGY    '
            WRITE(NULREF,'(1X,A,5(1X,E21.15))')
     &        'AVE',ZVORAVE,ZDIVAVE,ZTHEAVE(1),ZTHEAVE(2),ZKEAVE
          ELSE
            WRITE(NULREF,'(5(1X,A))') 'LEV'
     &        ,'    VORTICITY        '
     &        ,'    DIVERGENCE       '
     &        ,'   TEMPERATURE       '
     &        ,'   KINETIC ENERGY    '
            WRITE(NULREF,'(1X,A,4(1X,E21.15))')
     &        'AVE',ZVORAVE,ZDIVAVE,ZTHEAVE(1),ZKEAVE
          ENDIF
          I1=MIN(1,NFTHER)
          I2=MIN(2,NFTHER)
          DO JLEV=1,ILEVXG
            WRITE(NULREF,'(1X,I3,5(1X,E21.15))')JLEV
     &            ,ZVORNORM(JLEV),ZDIVNORM(JLEV)
     &            ,ZTHENORM(JLEV,I1),ZTHENORM(JLEV,I2),ZKENORM(JLEV)
          ENDDO
          CLOSE(NULREF)
        ENDIF

!     ------------------------------------------------------------------

!*       5.    Compare norms against reference output
!              --------------------------------------

        IF( LREFOUT .AND. NSTEP.EQ.NSTOP .AND. KINDPP.EQ.0 )THEN
          WRITE(CNAME,'("ref_",I3.3,"_",I4.4)')NSMAX,NSTOP
          INQUIRE(FILE=CNAME,EXIST=LLEXIST)
          IF( LLEXIST )THEN

            OPEN(NULREF,FILE=CNAME,ACTION='READ')

!  Surface Pressure

            READ(NULREF,'(1X,A35,1X,E21.15)') CDUMMY,ZSPNORM1
            ZSP=ZSPNORM-ZSPNORM1
            ZERROR=ZSP/ZSPNORM1
            ZERROR=SQRT(ZERROR*ZERROR)*100.

!  Skip over header and AVE line

            READ(NULREF,'(A)') CDUMMY
            READ(NULREF,'(A)') CDUMMY
            I1=MIN(1,NFTHER)
            I2=MIN(2,NFTHER)
            ZEPS=1.E-20
            ZSKDIF=0.
            ZSKREF=0.
            ZSVDIF=0.
            ZSVREF=0.
            ZSDDIF=0.
            ZSDREF=0.
            ZSTDIF=0.
            ZSTREF=0.
            ZSRDIF=0.
            ZSRREF=0.

!  Loop over levels

            DO JLEV=1,ILEVXG
              READ(NULREF,'(1X,I3,5(1X,E21.15))')ILEV,ZVOR1,ZDIV1,
     &          ZTHE1,ZTHE2,ZKE1
              IF( ILEV.NE.JLEV )THEN
                WRITE(NULOUT,'(" SPNORM: PROBLEM IN READING REFERENCE ",
     &            "LEVELS,ILEV=",I3," JLEV=",I3)')ILEV,JLEV
                CALL ABOR1('SPNORM: LREFOUT LEVEL PROBLEM")')
              ENDIF

!  Vorticity

              ZVDIF=ZVORNORM(JLEV)-ZVOR1
              ZSVDIF=ZSVDIF+SQRT(ZVDIF*ZVDIF)
              ZSVREF=ZSVREF+SQRT(ZVOR1*ZVOR1)
              IF( ZSVDIF.GT.0. )THEN
                ZERROR=MAX(ZERROR,ZSVDIF/(ZSVREF+ZEPS)*100.)
              ENDIF

!  Divergence

              ZDDIF=ZDIVNORM(JLEV)-ZDIV1
              ZSDDIF=ZSDDIF+SQRT(ZDDIF*ZDDIF)
              ZSDREF=ZSDREF+SQRT(ZDIV1*ZDIV1)
              IF( ZSDDIF.GT.0. )THEN
                ZERROR=MAX(ZERROR,ZSDDIF/(ZSDREF+ZEPS)*100.)
              ENDIF

!  Temperature

              ZTDIF=ZTHENORM(JLEV,I1)-ZTHE1
              ZSTDIF=ZSTDIF+SQRT(ZTDIF*ZTDIF)
              ZSTREF=ZSTREF+SQRT(ZTHE1*ZTHE1)
              IF( ZSTDIF.GT.0. )THEN
                ZERROR=MAX(ZERROR,ZSTDIF/(ZSTREF+ZEPS)*100.)
              ENDIF

!  Humidity

              ZRDIF=ZTHENORM(JLEV,I2)-ZTHE2
              ZSRDIF=ZSRDIF+SQRT(ZRDIF*ZRDIF)
              ZSRREF=ZSRREF+SQRT(ZTHE2*ZTHE2)
              IF( ZSRDIF.GT.0. )THEN
                ZERROR=MAX(ZERROR,ZSRDIF/(ZSRREF+ZEPS)*100.)
              ENDIF

!  Kinetic Energy

              ZKDIF=ZKENORM(JLEV)-ZKE1
              ZSKDIF=ZSKDIF+SQRT(ZKDIF*ZKDIF)
              ZSKREF=ZSKREF+SQRT(ZKE1*ZKE1)
              IF( ZSKDIF.GT.0. )THEN
                ZERROR=MAX(ZERROR,ZSKDIF/(ZSKREF+ZEPS)*100.)
              ENDIF
            ENDDO

            CLOSE(NULREF)

!  Display results of error calculation

            WRITE(CNAME,'("res_",I3.3,"_",I4.4)')NSMAX,NSTOP
            OPEN(NULREF,FILE=CNAME)
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(15X,"Results of ERROR calculation")')
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(" The error calculated from the results",
     &        " shows")')
            IF( ZERROR.GT.0.1E-1 )THEN
              WRITE(NULREF,'(" that the calculations are NOT correct")')
            ELSE
              WRITE(NULREF,'(" that the calculations are correct")')
            ENDIF
            WRITE(NULREF,'(" ")')
            WRITE(NULREF,'(" The maximum error is = ",F15.5," %")')
     &        ZERROR
            WRITE(NULREF,'(" ")')
            CLOSE(NULREF)
          ENDIF
        ENDIF

!     ------------------------------------------------------------------

!*       6.    Print spectrums at total wave number N.
!              ---------------------------------------

        IF(LLPRTAL.AND.NPROC.EQ.1) THEN
          WRITE(NULOUT,'('' SPECTRUM (TOTAL WAVE NUMBER N)  '')')

          WRITE(NULOUT,'('' KINETIC ENERGY SPECTRUM '')')
          CLVAR='NKE '
          CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZNKEG)

          WRITE(NULOUT,'('' VORTICITY      SPECTRUM '')')
          CLVAR='NVOR'
          CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZNVORG)

          WRITE(NULOUT,'('' DIVERGENCE     SPECTRUM '')')
          CLVAR='NDIV'
          CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZNDIVG)

          IF(NFTHER.GE.1)THEN
            WRITE(NULOUT,'('' TEMPERATURE    SPECTRUM '')')
            CLVAR='NT  '
            CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZNTHEG(1,0,1))
          ENDIF

          IF(NFTHER.GE.2)THEN
            WRITE(NULOUT,'('' HUMIDITY       SPECTRUM '')')
            CLVAR='NQ  '
            CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZNTHEG(1,0,2))
          ENDIF

          IF (KINDPP.EQ.0)THEN
            WRITE(NULOUT,'('' SURFACE PRESSURE  SPECTRUM '')')
          ELSE
            WRITE(NULOUT,'(''     MSL PRESSURE  SPECTRUM '')')
          ENDIF
          CLVAR='NSP '
          CALL PRTSPNO(NULOUT,1,1,NSMAX,CLVAR,ZNSPG)

          IF (KINDPP.EQ.0)THEN
            WRITE(NULOUT,'('' OROGRAPHY SPECTRUM '')')
            CLVAR='NORO'
            CALL PRTSPNO(NULOUT,1,1,NSMAX,CLVAR,ZNSPORG)
          ENDIF

        ENDIF

!     ------------------------------------------------------------------

!*       7.    Print spectrums at zonal wave number M.
!              ---------------------------------------

        IF(LLPRTAL) THEN
          WRITE(NULOUT,'('' SPECTRUM (ZONAL WAVE NUMBER M)  '')')

          WRITE(NULOUT,'('' KINETIC ENERGY SPECTRUM '')')
          CLVAR='MKE '
          CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZMKEG)

          WRITE(NULOUT,'('' VORTICITY      SPECTRUM '')')
          CLVAR='MVOR'
          CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZMVORG)

          WRITE(NULOUT,'('' DIVERGENCE     SPECTRUM '')')
          CLVAR='MDIV'
          CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZMDIVG)

          IF(NFTHER.GE.1)THEN
            WRITE(NULOUT,'('' TEMPERATURE    SPECTRUM '')')
            CLVAR='MT  '
            CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZMTHEG(1,0,1))
          ENDIF

          IF(NFTHER.GE.2)THEN
            WRITE(NULOUT,'('' HUMIDITY       SPECTRUM '')')
            CLVAR='MQ  '
            CALL PRTSPNO(NULOUT,NFLEVG,ILEVXG,NSMAX,CLVAR,ZMTHEG(1,0,2))
          ENDIF

          IF (KINDPP.EQ.0)THEN
            WRITE(NULOUT,'('' SURFACE PRESSURE  SPECTRUM '')')
          ELSE
            WRITE(NULOUT,'(''     MSL PRESSURE  SPECTRUM '')')
          ENDIF
          CLVAR='MSP '
          CALL PRTSPNO(NULOUT,1,1,NSMAX,CLVAR,ZMSPG)

          IF (KINDPP.EQ.0)THEN
            WRITE(NULOUT,'('' OROGRAPHY SPECTRUM '')')
            CLVAR='MORO'
            CALL PRTSPNO(NULOUT,1,1,NSMAX,CLVAR,ZMSPORG)
          ENDIF

        ENDIF

!     ------------------------------------------------------------------

!*       8.1   Compute norms of derivatives in spectral space.
!              -----------------------------------------------

        IF(LLPRTAL) THEN
          DO JVAR=1,NFTHER
            CALL SPNORMAVE(ZMTHEDEG(1,0,JVAR),NFLEVG,ILEVXG,.FALSE.,
     &                     ZTHENORM(1,JVAR),ZTHEAVE(JVAR))
          ENDDO

          IF(NFD2D.GT.0)THEN
            CALL SPNORMAVE(ZMSPDEG,1,1,.FALSE.,ZSPNORM,ZSPAVE)
          ELSE
            ZSPNORM=-.9999999
            ZSPAVE =-.9999999
          ENDIF
        ENDIF

!*       8.2   Print averages of derivatives
!              -----------------------------

        IF(LLPRTAL) THEN

          I1=MIN(1,NFTHER)
          I2=MIN(2,NFTHER)

          WRITE(NULOUT,'(A)')
     &      ' *** NORMS OF DERIVATIVES IN SPECTRAL SPACE ***'
          IF (NFTHER.GT.0) THEN
            IF (KINDPP.EQ.0) THEN
              WRITE(NULOUT,'(4(1X,A))') 'LEV','    TEMPERATURE     '
     &           ,'     HUMIDITY       ',' SURFACE PRESSURE   '
            ELSEIF (KINDPP.EQ.1) THEN
              WRITE(NULOUT,'(4(1X,A))') 'LEV','    TEMPERATURE     '
     &           ,'     HUMIDITY       ','     MSL PRESSURE   '
            ENDIF
            WRITE(NULOUT,'(1X,A,3(1X,E21.15))') 'AVE',ZTHEAVE(I1)
     &         ,ZTHEAVE(I2),ZSPNORM
            DO JLEV=1,ILEVXG
              WRITE(NULOUT,'(1X,I3,2(1X,E21.15))')JLEV,ZTHENORM(JLEV,I1)
     &          ,ZTHENORM(JLEV,I2)
            ENDDO
          ELSE
            IF (KINDPP.EQ.0) THEN
              WRITE(NULOUT,'(1X,A)') ' SURFACE PRESSURE   '
            ELSEIF (KINDPP.EQ.1) THEN
              WRITE(NULOUT,'(1X,A)') '     MSL PRESSURE   '
            ENDIF
            WRITE(NULOUT,'(1X,A,1X,E21.15)') 'AVE',ZSPNORM
          ENDIF
        ENDIF
      ENDIF

      IF (LLCOROG) CALL FLUSH(NULOUT)

      LLCOROG=.FALSE.
      CALL GSTATS(12,1)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SPNORM
