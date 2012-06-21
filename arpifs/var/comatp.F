      SUBROUTINE COMATP(LDINV,KINFO,KMXLEN,KMXNVO,KOBS,KOBSTYPE,
     &                  KCOUNTU,KCOUNTV,KCOUNTT,KCOUNTH,KCOUNTZ,
     &                  KCOUNTLW,KCOUNTCC,KCOUNTP,KCOUNTQ,
     &                  PUO,PVO,PTO,PHO,PZO,PCLWO,PCCO,PPO,PPQ,
     &                  POM1W,POM1THZ,POM1CL,POM1P,POM1Q)

!**** *COMATP* - COMPUTE THE INVERSE OF THE OBSERVATION ERROR CORRELATION
!                MATRIX

!      PATRICK MOLL         DMN

!     PURPOSE
!     -------

!        THE AIM OF THIS ROUTINE IS TO COMPUTE THE INVERSE OF THE OBSE-
!     RVATION ERROR CORRELATION MATRIX FOR A GIVEN OBS., TAKING INTO
!     ACCOUNT THE CORRELATIONS BETWEEN THE VARIABLES, AND MINIMISING
!     THE GENERAL COST OF THIS COMPUTATION IN INVERSING THE DIAGONAL
!     BLOCKS OF THE MATRIX (AND NOT THE WHOLE MATRIX).

!**   INTERFACE
!     ---------

!        CALL COMATP(LDINV,KINFO,KMXLEN,KMXNVO,KOBS,KOBSTYPE,
!                    KCOUNTU,KCOUNTV,KCOUNTT,KCOUNTH,KCOUNTZ,
!                    KCOUNTLW,KCOUNTCC,KCOUNTP,KCOUNTQ,
!                    PUO,PVO,PTO,PHO,PZO,PCLWO,PCCO,PPO,PPQ,
!                    POM1W,POM1THZ,POM1CL,POM1P,POM1Q)
!     WHERE LDINV   = SWITCH TO INVERTO/NOT INVERT THE O-MATRICES
!           KINFO   = INFORMATION ARRAY ABOUT WHAT TO USE AND WHAT TO DO
!           KMXLEN  = MAX NUMBER OF OBSERVATIONS IN A SET
!           KMXNVO  = MAX NUMBER OF LEVELS IN A TEMP
!           KOBS    = NUMBER (NUMERO) OF THE OBS TO BE TREATED
!           KOBSTYPE= OBS. TYPE
!           KCOUNTU = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF U TO BE TREATED
!           KCOUNTV = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF V TO BE TREATED
!           KCOUNTT = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF T TO BE TREATED
!           KCOUNTH = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF HU TO BE TREATED
!           KCOUNTZ = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF Z TO BE TREATED
!           KCOUNTLW= ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF LW TO BE TREATED
!           KCOUNTCC= ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF CC TO BE TREATED
!           KCOUNTP = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF Ps TO BE TREATED
!           KCOUNTQ = ARRAY CONTAINING THE EFFECTIVE NUMBER OF
!                     OBSERVATIONS OF Q TO BE TREATED
!           PUO     = ARRAY CONTAINING THE PRESSURE OF U OBSERVATION
!                     TO BE TREATED
!           PVO     = ARRAY CONTAINING THE PRESSURE OF V OBSERVATION
!                     TO BE TREATED
!           PTO     = ARRAY CONTAINING THE PRESSURE OF T OBSERVATION
!                     TO BE TREATED
!           PHO     = ARRAY CONTAINING THE PRESSURE OF RH OBSERVATION
!                     TO BE TREATED
!           PZO     = ARRAY CONTAINING THE PRESSURE OF Z OBSERVATION
!                     TO BE TREATED
!           PCLWO   = ARRAY CONTAINING THE PRESSURE OF LW OBSERVATION
!                     TO BE TREATED
!           PCCO    = ARRAY CONTAINING THE PRESSURE OF CC OBSERVATION
!                     TO BE TREATED
!           PPO     = ARRAY CONTAINING THE HEIGHTS OF Ps OBSERVATION
!                     TO BE TREATED
!           PPQ     = ARRAY CONTAINING THE PRESSURE OF Q OBSERVATION
!                     TO BE TREATED
!           POM1W   = INVERSE OBSERVATION ERROR CORRELATION MATRIX FOR
!                     WIND
!           POM1THZ = INVERSE OBSERVATION ERROR CORRELATION MATRIX FOR
!                     T, RH AND Z
!           POM1CL  = INVERSE OBSERVATION ERROR CORRELATION MATRIX FOR
!                     CLOUD COVER AND LIQUIED WATER
!           POM1P   = INVERSE OBSERVATION ERROR CORRELATION MATRIX FOR
!                     Ps
!           POM1Q   = INVERSE OBSERVATION ERROR CORRELATION MATRIX FOR
!                     Q


!**   METHOD
!     ------

!        THIS ROUTINE IS IN 5 (FOR TIME BEING) PARTS:
!     1. COMPUTATION OF THE BLOCKS CONCERNING THE WIND, INVERSION OF THESE
!        BLOCKS AND REPLACEMENT IN THE MATRIX POM1W.
!     2. IDEM FOR T, RH AND Z IN THE MATRIX POM1THZ.
!     3. IDEM FOR CLOUD IN THE MATRIX POM1CL.
!     4. IDEM FOR PRESSURE IN THE MATRIX POM1P.
!     5. IDEM FOR SPECIFIC HUMIDITY IN THE MATRIX POM1Q.


!     MODIFICATIONS
!     -------------

!     P. MOLL  90-06-25
!     P. MOLL  90-07-02
!     P. MOLL  90-09-11
!     D. VASILJEVIC 90-11-20
!     D. VASILJEVIC 90-01-30

!     ------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP
      USE YOMCOCTP , ONLY : NTEMP
      USE YOMEROB  , ONLY : RCXR     ,RCZRCOR  ,NMXXENT  ,NMXYENT  ,
     &            NWINDE   ,NUENTR   ,NVENTR   ,NMASHE   ,NTENTR   ,
     &            NHENTR   ,NZENTR   ,NCLOUE   ,NCLWENTR ,NCCENTR  ,
     &            NPRESE   ,NPSENTR  ,NSPEHE   ,NQENTR

      IMPLICIT LOGICAL(L)
      CHARACTER*9 CLMETHOD
      INTEGER
     & KINFO   (NMXYENT,NMXXENT,NMXOTP)
     &,KCOUNTU (KMXLEN) , KCOUNTV (KMXLEN)
     &,KCOUNTT (KMXLEN) , KCOUNTH (KMXLEN) , KCOUNTZ (KMXLEN)
     &,KCOUNTLW(KMXLEN) , KCOUNTCC(KMXLEN)
     &,KCOUNTP (KMXLEN) , KCOUNTQ (KMXLEN)
      REAL
     & PUO    (  KMXLEN,  KMXNVO),PVO    (  KMXLEN,  KMXNVO)
     &,PTO    (  KMXLEN,  KMXNVO),PHO    (  KMXLEN,  KMXNVO)
     &,PZO    (  KMXLEN,  KMXNVO),PCLWO  (  KMXLEN,  KMXNVO)
     &,PCCO   (  KMXLEN,  KMXNVO),PPO    (  KMXLEN,  KMXNVO)

     &,POM1W  (NWINDE*KMXNVO,NWINDE*KMXNVO)
     &,POM1THZ(NMASHE*KMXNVO,NMASHE*KMXNVO)
     &,POM1CL (NCLOUE*KMXNVO,NCLOUE*KMXNVO)
     &,POM1P  (NPRESE*KMXNVO,NPRESE*KMXNVO)
     &,POM1Q  (NSPEHE*KMXNVO,NSPEHE*KMXNVO)
     &,ZOM1   (NWINDE*KMXNVO,NWINDE*KMXNVO)
     &,ZCOSTR(2)
!*
!     ------------------------------------------------------------------

!        0.       TEMPORARY CORRELATION FUNCTIONS
!                 --------------------------------

      ZCORUU(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORVV(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORTT(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORHH(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORZZ(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORCC(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORLW(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORPP(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      ZCORQQ(P1,P2)=EXP(-(P1-P2)*(P1-P2)/1.        )
      SORZTR(PL)=(((((RCXR(7)*PL + RCXR(6) )*PL + RCXR(5) )*PL +
     &          RCXR(4) )*PL + RCXR(3) )*PL + RCXR(2) )*PL + RCXR(1)
      SZRCOR(P1,P2)= EXP(-RCZRCOR(1)*(SORZTR(LOG(P1))-
     &                                SORZTR(LOG(P2)))**2 )

      ZCORUV(P1,P2)=EXP(-(P1-P2)*(P1-P2)/50000000.)
      ZCORTH(P1,P2)=EXP(-(P1-P2)*(P1-P2)/50000000.)
      ZCORTZ(P1,P2)=EXP(-(P1-P2)*(P1-P2)/50000000.)
      ZCORHZ(P1,P2)=EXP(-(P1-P2)*(P1-P2)/50000000.)
      ZCORCL(P1,P2)=EXP(-(P1-P2)*(P1-P2)/50000000.)

#include "qastat.h"

! B.5 RADIOSONDAGES:
!     - - - - - - - -
!  GEOPOTENTIEL ET TEMPERATURE:
      ZFCZZO5(P1,P2,PKZO5) = FV(P1,P2,PKZO5)
      ZFCTZO5(P1,P2,PKZO5) = FRVTZ(P1,P2,PKZO5)
      ZFCZTO5(P1,P2,PKZO5) = FRVZT(P1,P2,PKZO5)
      ZFCTTO5(P1,P2,PKZO5) = FRVTT(P1,P2,PKZO5)
!  HUMIDITES:
      ZFCHHO5(P1,P2,PKHO5) = FV(P1,P2,PKHO5)
!  VENTS:
      ZFCUUO5(P1,P2,PKUO5) = FV(P1,P2,PKUO5)

! B.6 PILOT:
!     - - - -
!  VENTS:
      ZFCUUO6(P1,P2,PKUO6) = FV(P1,P2,PKUO6)

!*
!     ------------------------------------------------------------------

!        1.       INITIALISATION OF TABLES
!                 ------------------------

!*          1.0   PRESET

      CALL TSKVAL(ITASK,IGPTSK)
      LLINCHK =.FALSE.
      CLMETHOD='CHOLESKI'
      IAUXM   =0
      LLRH    =.FALSE.
      LLZ     =.FALSE.
      ILENGW  =NWINDE*KMXNVO
      ILENGTHZ=NMASHE*KMXNVO
      ILENGCL =NCLOUE*KMXNVO
      ILENGP  =NPRESE*KMXNVO
      ZEPS    =EPSILON(ZZZ)
      ZCOSTR(1)=1.
      ZCOSTR(2)=1.

!*          1.1   PRESET TABLES

      POM1W  (:,:)=0.
      POM1THZ(:,:)=0.
      POM1CL (:,:)=0.
      POM1P  (:,:)=0.
      POM1Q  (:,:)=0.
!*
!     ------------------------------------------------------------------

!        2.        INVERT AND REPLACE THE BLOCKS CONCERNING THE WIND
!                  -------------------------------------------------

!*          2.1   U CORRELATIONS

!*          2.1.1 U-U CORRELATION

      IF(KINFO(NUENTR,NUENTR,KOBSTYPE).EQ.1) THEN
        DO J1=1,KCOUNTU(KOBS)
          DO J2=1,J1
            POM1W(J1,J2)=ZCORUU(PUO(KOBS,J1),PUO(KOBS,J2))
            POM1W(J2,J1)=POM1W(J1,J2)
          ENDDO
        ENDDO

!*          2.1.2 U-V CORRELATION

        IF(KINFO(NUENTR,NVENTR,KOBSTYPE).EQ.1) THEN
          IDEB=KCOUNTU(KOBS)
          DO J1=1,KCOUNTU(KOBS)
            DO J2=1,KCOUNTV(KOBS)
              POM1W(J1,J2+IDEB)=ZCORUV(PUO(KOBS,J1),PVO(KOBS,J2))
              POM1W(J2+IDEB,J1)=POM1W(J1,J2+IDEB)
            ENDDO
          ENDDO

!*          2.2   INVERTING THE BLOCK MATRIX CONCERNING U

        ELSE
          ILEN   =  KCOUNTU(KOBS)
          IF(ILEN.NE.0)              THEN
            ZEPSCR = ZEPS * ILEN*ILEN
            IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &       POM1W,ILEN,ILENGW,ZEPSCR)
          ENDIF
        ENDIF
      ENDIF

!*          2.3   V CORRELATIONS (STORING AND THAN INVERTING DEPENDS ON
!                 U-V CORRELATION)

      IF(KINFO(NVENTR,NVENTR,KOBSTYPE).EQ.1)THEN
        IDEB=KCOUNTU(KOBS)*KINFO(NUENTR,NUENTR,KOBSTYPE)

!*          2.3.1 V-V CORRELATION IN THE CASE OF U-V CORRELATED
!                 1. STORE V-V IN POM1W
!                 2. INVERT POM1W

        IF(KINFO(NUENTR,NVENTR,KOBSTYPE).EQ.1)THEN
          DO J1=1,KCOUNTV(KOBS)
            DO J2=1,J1
              POM1W(J1+IDEB,J2+IDEB)=ZCORVV(PVO(KOBS,J1),PVO(KOBS,J2))
              POM1W(J2+IDEB,J1+IDEB)=POM1W(J1+IDEB,J2+IDEB)
            ENDDO
          ENDDO

          ILEN=KCOUNTU(KOBS)+KCOUNTV(KOBS)
          IF(ILEN.NE.0)       THEN
            ZEPSCR = ZEPS * ILEN*ILEN
            IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &       POM1W,ILEN,ILENGW,ZEPSCR)
          ENDIF

!*          2.3.2 V-V CORRELATION IN THE CASE OF U-V NON-CORRELATED
!                 1. STORE V-V IN ZOM1
!                 2. INVERT ZOM1
!                 3. COPY INVERTED ZOM1 AT THE APPROPIRIATE PLACE OF
!                    POM1W

        ELSE
          DO J1=1,KCOUNTV(KOBS)
            DO J2=1,J1
              ZOM1(J1,J2)=ZCORVV(PVO(KOBS,J1),PVO(KOBS,J2))
              ZOM1(J2,J1)=ZOM1(J1,J2)
            ENDDO
          ENDDO

          ILEN=KCOUNTV(KOBS)
          IF(ILEN.NE.0)              THEN
            ZEPSCR = ZEPS * ILEN*ILEN
            IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &       ZOM1,ILEN,ILENGW,ZEPSCR)
          ENDIF
          DO J1=1,KCOUNTV(KOBS)
            DO J2=1,J1
              POM1W(J1+IDEB,J2+IDEB)=ZOM1(J1,J2)
              POM1W(J2+IDEB,J1+IDEB)=ZOM1(J1,J2)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*          2.4   REINITIALISE ZOM1

      ZOM1(:,:)=0.
!*
!     ------------------------------------------------------------------

!        3.       INVERT AND REPLACE THE BLOCKS CONCERNING T ,RH AND ZZ
!                 -----------------------------------------------------

!*          3.1   TEMPERATURE

      IF(KINFO(NTENTR,NTENTR,KOBSTYPE).EQ.1) THEN

!*          3.1.1 T-T CORRELATION

        DO J1=1,KCOUNTT(KOBS)
          DO J2=1,J1
            POM1THZ(J1,J2)=ZCORTT(PTO(KOBS,J1),PTO(KOBS,J2))
            POM1THZ(J2,J1)=POM1THZ(J1,J2)
          ENDDO
        ENDDO

!*          3.1.2 T-RH CORRELATION

        IF(KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.1.OR.
     &   (KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &   KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1)     ) THEN
          IDEBH=KCOUNTT(KOBS)
          DO J1=1,KCOUNTT(KOBS)
            DO J2=1,KCOUNTH(KOBS)
              POM1THZ(J1,J2+IDEBH)=ZCORTH(PTO(KOBS,J1),PHO(KOBS,J2))
              POM1THZ(J2+IDEBH,J1)=POM1THZ(J1,J2+IDEBH)
            ENDDO
          ENDDO
        ENDIF

!*          3.1.3 T-Z CORRELATION

        IF(KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1)    THEN
          IF(KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.1)    THEN
            IAUXM=KCOUNTH(KOBS)*KINFO(NTENTR,NHENTR,KOBSTYPE)
          ELSEIF(KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1) THEN
            IAUXM=KCOUNTH(KOBS)*KINFO(NHENTR,NZENTR,KOBSTYPE)
          ELSE
            IAUXM=0
          ENDIF
          IDEBZ=KCOUNTT(KOBS)+IAUXM
          DO J1=1,KCOUNTT(KOBS)
            DO J2=1,KCOUNTZ(KOBS)
              POM1THZ(J1,J2+IDEBZ)=ZCORTZ(PTO(KOBS,J1),PZO(KOBS,J2))
              POM1THZ(J2+IDEBZ,J1)=POM1THZ(J1,J2+IDEBZ)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*       3.2      RELATIVE HUMIDITY (STORING DEPENDS ON T-RH AND RH-Z
!                 CORRELATIONS)

      IF(KINFO(NHENTR,NHENTR,KOBSTYPE).EQ.1) THEN

!*       3.2.1    RH-RH CORRELATION IN THE CASE OF T-RH/RH-Z/T-Z
!                 CORRELATED
!                 1. STORE RH-RH IN POM1THZ
!                 2. AND IF RH-Z CORRRELATED STORE IT ALSO IN POM1THZ

        IF(KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.1.OR.
     &   (KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &   KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1)    ) THEN
          IDEBH=KCOUNTT(KOBS)
          DO J1=1,KCOUNTH(KOBS)
            DO J2=1,J1
              POM1THZ(J1+IDEBH,J2+IDEBH)=ZCORHH(PHO(KOBS,J1),
     &         PHO(KOBS,J2) )
              POM1THZ(J2+IDEBH,J1+IDEBH)=POM1THZ(J1+IDEBH,J2+IDEBH)
            ENDDO
          ENDDO

          IF(KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1)THEN
            IDEBH=KCOUNTT(KOBS)
            IDEBZ=KCOUNTT(KOBS)+KCOUNTH(KOBS)
            DO J1=1,KCOUNTH(KOBS)
              DO J2=1,KCOUNTZ(KOBS)
                POM1THZ(J1+IDEBH,J2+IDEBZ)=ZCORHZ(PHO(KOBS,J1),
     &           PZO(KOBS,J2))
                POM1THZ(J2+IDEBZ,J1+IDEBH)=POM1THZ(J1+IDEBH,J2+IDEBZ)
              ENDDO
            ENDDO
          ENDIF

!*       3.2.2    RH-RH CORRELATION IN THE CASE OF T-RH/RH-Z
!                 NON-CORRELATED
!                 1. STORE RH-RH IN ZOM1

        ELSE
          DO J1=1,KCOUNTH(KOBS)
            DO J2=1,J1
              ZOM1(J1,J2)=ZCORHH(PHO(KOBS,J1),PHO(KOBS,J2))
              ZOM1(J2,J1)=ZOM1(J1,J2)
              LLRH = .TRUE.
            ENDDO
          ENDDO

          IF(KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1) THEN
            IDEBH=KCOUNTH(KOBS)
            DO J1=1,KCOUNTH(KOBS)
              DO J2=1,KCOUNTH(KOBS)
                ZOM1(J1,J2+IDEBH)=ZCORHZ(PHO(KOBS,J1),
     &           PZO(KOBS,J2))
                ZOM1(J2+IDEBH,J1)=ZOM1(J1,J2+IDEBH)
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDIF

!*          3.3    GEOPOTENTIAL (STORING DEPENDS ON T-Z AND RH-Z
!                  CORRELATIONS)

      IF(KINFO(NZENTR,NZENTR,KOBSTYPE).EQ.1)THEN

!*          3.3.1  Z-Z CORRELATION IF T-Z CORRELATED
!                  1. STORE Z-Z IN POM1THZ

        IF(KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1.OR.
     &   (KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &   KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.1)    )       THEN
          IF(KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &     KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.1)            THEN
            IAUXM=KINFO(NHENTR,NZENTR,KOBSTYPE)*
     &       KINFO(NTENTR,NHENTR,KOBSTYPE)
          ELSE
            IAUXM=0
          ENDIF
          IDEBZ=KCOUNTT(KOBS)+KCOUNTH(KOBS)*IAUXM
          DO J1=1,KCOUNTZ(KOBS)
            DO J2=1,J1
              IF(KOBSTYPE.EQ.NTEMP )    THEN
                POM1THZ(J1+IDEBZ,J2+IDEBZ)=0.8*SZRCOR(PZO(KOBS,J1),
     &           PZO(KOBS,J2) )
              ELSE
                POM1THZ(J1+IDEBZ,J2+IDEBZ)=ZCORZZ(PZO(KOBS,J1),
     &           PZO(KOBS,J2))
              ENDIF
              POM1THZ(J2+IDEBZ,J1+IDEBZ)=POM1THZ(J1+IDEBZ,J2+IDEBZ)
            ENDDO
          ENDDO
          IF(KOBSTYPE.EQ.NTEMP)     THEN
            DO J1=1,KCOUNTZ(KOBS)
              POM1THZ(J1+IDEBZ,J1+IDEBZ)=SZRCOR(PZO(KOBS,J1),
     &         PZO(KOBS,J1) )
            ENDDO
          ENDIF

!*          3.3.2  Z-Z CORRELATION IF T-Z NON CORRELATED
!                  1. STORE Z-Z IN ZOM1

        ELSE
          IDEBZ=KCOUNTH(KOBS)*(1-KINFO(NTENTR,NHENTR,KOBSTYPE))*
     &     KINFO(NHENTR,NHENTR,KOBSTYPE)
          DO J1=1,KCOUNTZ(KOBS)
            DO J2=1,J1
              IF(KOBSTYPE.EQ.NTEMP )    THEN
                ZOM1(J1+IDEBZ,J2+IDEBZ)=0.8 * SZRCOR(PZO(KOBS,J1),
     &           PZO(KOBS,J2) )
              ELSE
                ZOM1(J1+IDEBZ,J2+IDEBZ)=ZCORZZ(PZO(KOBS,J1),
     &           PZO(KOBS,J2) )
              ENDIF
              ZOM1(J2+IDEBZ,J1+IDEBZ)=ZOM1(J1+IDEBZ,J2+IDEBZ)
              LLZ=.TRUE.
            ENDDO
          ENDDO
          IF(KOBSTYPE.EQ.NTEMP)      THEN
            DO J1=1,KCOUNTZ(KOBS)
              ZOM1(J1+IDEBZ,J1+IDEBZ)=SZRCOR(PZO(KOBS,J1),
     &                                        PZO(KOBS,J1) )
            ENDDO
          ENDIF
        ENDIF
      ENDIF

!*          3.4   INVERSION OF POM1THZ BLOCKS FOR  T, H, Z AND
!                 PREPARATION OF SPACE IF THERE IS ANYTHING TO
!                 RETURN FROM THE ZOM1

      IF(KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.1.OR.
     &   (KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &    KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1)    ) THEN
        IAUXM=1
      ELSE
        IAUXM=0
      ENDIF
      ISIZP=KCOUNTT(KOBS)*KINFO(NTENTR,NTENTR,KOBSTYPE) +
     &      KCOUNTH(KOBS)*IAUXM +
     &      KCOUNTZ(KOBS)*KINFO(NTENTR,NZENTR,KOBSTYPE)
      IF(ISIZP.NE.0) THEN
        ZEPSCR = ZEPS * ISIZP*ISIZP
        IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &   POM1THZ,ISIZP,ILENGTHZ,ZEPSCR)
        IF(KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &   KINFO(NHENTR,NHENTR,KOBSTYPE).EQ.1.AND.
     &   KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.0.AND.
     &   KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.0     ) THEN

!*          3.4.1  PREPARE THE POM1THZ SPACE IN THE CASE THAT T-RH ARE
!                  NOT CORRELATED BUT T-Z ARE FOR FINAL STORING OF
!                  THE ZOM1 INVERTION

          IDEBZ=KCOUNTT(KOBS)+KCOUNTH(KOBS)
          IDEBH=KCOUNTT(KOBS)
          DO J1=KCOUNTZ(KOBS),1,-1
            DO J2=1,KCOUNTT(KOBS)
              POM1THZ(J2,J1+IDEBZ)=POM1THZ(J2,J1+IDEBH)
              POM1THZ(J2,J1+IDEBH)=0.
              POM1THZ(J1+IDEBZ,J2)=POM1THZ(J2,J1+IDEBZ)
              POM1THZ(J1+IDEBH,J2)=0.
            ENDDO
          ENDDO
          DO J1=KCOUNTZ(KOBS),1,-1
            DO J2=KCOUNTZ(KOBS),1,-1
              POM1THZ(J2+IDEBZ,J1+IDEBZ)=POM1THZ(J2+IDEBH,J1+IDEBH)
              POM1THZ(J2+IDEBH,J1+IDEBH)=0.
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*          3.5   INVERSION OF ZOM1 BLOCKS AND RETURN OF RESULT
!                 TO THE POM1THZ

      ISIZZ   =0
      IF (LLRH) ISIZZ=ISIZZ+KCOUNTH(KOBS)
      IF (LLZ ) ISIZZ=ISIZZ+KCOUNTZ(KOBS)
      IF(ISIZZ.NE.0) THEN
        IF(KINFO(NTENTR,NHENTR,KOBSTYPE)+KINFO(NTENTR,NZENTR,KOBSTYPE)+
     &   KINFO(NHENTR,NZENTR,KOBSTYPE).EQ.0) THEN

!*          3.5.1 NO CROSS-CORRELATION WHATSOEVER BUT RH-RH PRESENT
!                 1. INVERT ZOM1 BLOCK
!                 2. COPY THE RESULT AT THE APPROPIRITE PART OF POM1THZ

          IF(KINFO(NHENTR,NHENTR,KOBSTYPE).EQ.1) THEN
            ILEN=KCOUNTH(KOBS)
            IF(ILEN.NE.0)         THEN
              ZEPSCR = ZEPS * ILEN*ILEN
              IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &         ZOM1,ILEN,ILENGW,ZEPSCR)
              DO J1=1,KCOUNTH(KOBS)
                DO J2=1,KCOUNTH(KOBS)
                  POM1THZ(J1+ISIZP,J2+ISIZP)=ZOM1(J1,J2)
                ENDDO
              ENDDO
            ENDIF
          ENDIF

!*          3.5.2 NO CROSS-CORRELATION WHATSOEVER BUT Z-Z PRESENT
!                 1. COPY ZOM1 INTO ZOM1 (MAYBE DIFFERENT POSITONS)
!                 2. INVERT ZOM1 BLOCK
!                 3. COPY THE RESULT AT THE APPROPIRITE PART OF POM1THZ

          IF(KINFO(NZENTR,NZENTR,KOBSTYPE).EQ.1)THEN
            IDEB=KCOUNTH(KOBS)*KINFO(NHENTR,NHENTR,KOBSTYPE)
            DO J1=1,KCOUNTZ(KOBS)
              DO J2=1,KCOUNTZ(KOBS)
                ZOM1(J1,J2)=ZOM1(J1+IDEB,J2+IDEB)
              ENDDO
            ENDDO

            ILEN=KCOUNTZ(KOBS)
            IF(ILEN.NE.0)         THEN
              ZEPSCR = ZEPS * ILEN*ILEN
              IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &         ZOM1,ILEN,ILENGW,ZEPSCR)
              DO J1=1,KCOUNTZ(KOBS)
                DO J2=1,KCOUNTZ(KOBS)
                  POM1THZ(J1+ISIZP+IDEB,J2+ISIZP+IDEB)=ZOM1(J1,J2)
                ENDDO
              ENDDO
            ENDIF
          ENDIF

!*          3.5.3 ADDITONAL CASE (INVERSION OF THE WHOLE ZOM1 EG.
!                 H-H/H-Z/Z-Z

        ELSE
          IF(KINFO(NTENTR,NZENTR,KOBSTYPE).EQ.1.AND.
     &     KINFO(NHENTR,NHENTR,KOBSTYPE).EQ.1.AND.
     &     KINFO(NTENTR,NHENTR,KOBSTYPE).EQ.0     ) THEN
            ISIZP=KCOUNTT(KOBS)
          ENDIF
          ZEPSCR = ZEPS * ISIZZ*ISIZZ
          IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &     ZOM1,ISIZZ,ILENGW,ZEPSCR)
          DO J1=1,ISIZZ
            DO J2=1,ISIZZ
              POM1THZ(J1+ISIZP,J2+ISIZP)=ZOM1(J1,J2)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*          3.6   REINITIALISE ZOM1

      ZOM1(:,:)=0.
!*
!     ------------------------------------------------------------------

!        4.        INVERT AND REPLACE THE BLOCKS CONCERNING CLOUDS
!                  -----------------------------------------------

!*          4.1   CLOUD LIQUIED WATER CORRELATION

!*          4.1.1 CLW-CLW

      IF(KINFO(NCLWENTR,NCLWENTR,KOBSTYPE).EQ.1) THEN
        DO J1=1,KCOUNTLW(KOBS)
          DO J2=1,J1
            POM1CL(J1,J2)=ZCORLW(PCLWO(KOBS,J1),PCLWO(KOBS,J2))
            POM1CL(J2,J1)=POM1CL(J1,J2)
          ENDDO
        ENDDO

!*          4.1.2 CLW-CC CORRELATION

        IF(KINFO(NCLWENTR,NCCENTR ,KOBSTYPE).EQ.1) THEN
          IDEB=KCOUNTLW(KOBS)
          DO J1=1,KCOUNTLW(KOBS)
            DO J2=1,KCOUNTCC(KOBS)
              POM1CL(J1,J2+IDEB)=ZCORCL(PCLWO(KOBS,J1),PCCO(KOBS,J2))
              POM1CL(J2+IDEB,J1)=POM1CL(J1,J2+IDEB)
            ENDDO
          ENDDO
        ELSE

!*          4.2   INVERTING THE BLOCK MATRIX CONCERNING CLW

          ILEN   =  KCOUNTLW(KOBS)
          IF(ILEN.NE.0)              THEN
            ZEPSCR = ZEPS * ILEN*ILEN
            IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &       POM1CL,ILEN,ILENGCL,ZEPSCR)
          ENDIF
        ENDIF
      ENDIF

!*          4.3   CC CORRELATIONS (STORING AND THAN INVERTING DEPENDS ON
!                 CLW-CC CORRELATION)

      IF(KINFO(NCCENTR,NCCENTR,KOBSTYPE).EQ.1)THEN
        IDEB=KCOUNTLW(KOBS)*KINFO(NCLWENTR,NCLWENTR,KOBSTYPE)

!*          4.3.1 CC-CC CORRELATION IN THE CASE OF CLW-CC CORRELATED
!                 1. STORE CC-CC IN POM1CL
!                 2. INVERT POM1CL

        IF(KINFO(NCLWENTR,NCCENTR ,KOBSTYPE).EQ.1)THEN
          DO J1=1,KCOUNTCC(KOBS)
            DO J2=1,J1
              POM1CL(J1+IDEB,J2+IDEB)=ZCORCC(PCCO(KOBS,J1),PCCO(KOBS,
     &         J2))
              POM1CL(J2+IDEB,J1+IDEB)=POM1CL(J1+IDEB,J2+IDEB)
            ENDDO
          ENDDO

          ILEN=KCOUNTLW(KOBS)+KCOUNTCC(KOBS)
          IF(ILEN.NE.0)       THEN
            ZEPSCR = ZEPS * ILEN*ILEN
            IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &       POM1CL,ILEN,ILENGCL,ZEPSCR)
          ENDIF

!*          4.3.2 CC-CC CORRELATION IN THE CASE OF CLW-CC NON-CORRELATED
!                 1. STORE CC-CC IN ZOM1
!                 2. INVERT ZOM1
!                 3. COPY INVERTED ZOM1 AT THE APPROPIRIATE PLACE OF
!                    POM1CL

        ELSE
          DO J1=1,KCOUNTCC(KOBS)
            DO J2=1,J1
              ZOM1(J1,J2)=ZCORCC(PCCO(KOBS,J1),PCCO(KOBS,J2))
              ZOM1(J2,J1)=ZOM1(J1,J2)
            ENDDO
          ENDDO

          ILEN=KCOUNTCC(KOBS)
          IF(ILEN.NE.0)              THEN
            ZEPSCR = ZEPS * ILEN*ILEN
            IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &       ZOM1,ILEN,ILENGCL,ZEPSCR)
          ENDIF
          DO J1=1,KCOUNTCC(KOBS)
            DO J2=1,J1
              POM1CL(J1+IDEB,J2+IDEB)=ZOM1(J1,J2)
              POM1CL(J2+IDEB,J1+IDEB)=ZOM1(J1,J2)
            ENDDO
          ENDDO
        ENDIF
      ENDIF
!        ILEN   =  KCOUNTCC(KOBS)
!        IF(ILEN.NE.0)              THEN
!           ZEPSCR = ZEPS * ILEN*ILEN
!           IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
!    1                    POM1CL,ILEN,ILENGCL,ZEPSCR)
!        ENDIF
!     ENDIF
!*
!     ------------------------------------------------------------------

!        5.        INVERT AND REPLACE THE BLOCKS CONCERNING PRESSURE
!                  -------------------------------------------------

!*          5.1   Ps CORRELATION

!*          5.1.1 Ps-Ps

      IF(KINFO(NPSENTR ,NPSENTR ,KOBSTYPE).EQ.1) THEN
        DO J1=1,KCOUNTP(KOBS)
          DO J2=1,J1
            POM1P (J1,J2)=ZCORPP(PPO(KOBS,J1),PPO(KOBS,J2))
            POM1P (J2,J1)=POM1P (J1,J2)
          ENDDO
        ENDDO

!*          5.2   INVERTING THE BLOCK MATRIX CONCERNING Ps

        ILEN   =  KCOUNTP (KOBS)
        IF(ILEN.NE.0)              THEN
          ZEPSCR = ZEPS * ILEN*ILEN
          IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &     POM1P ,ILEN,ILENGP ,ZEPSCR)
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------

!        6.        INVERT AND REPLACE THE BLOCKS CONCERNING S.HUMIDITY
!                  ---------------------------------------------------

!*          6.1   Q CORRELATION

!*          6.1.1 Q-Q

      IF(KINFO(NQENTR  ,NQENTR  ,KOBSTYPE).EQ.1) THEN
        DO J1=1,KCOUNTP(KOBS)
          DO J2=1,J1
            POM1Q (J1,J2)=ZCORQQ(PPO(KOBS,J1),PPO(KOBS,J2))
            POM1Q (J2,J1)=POM1Q (J1,J2)
          ENDDO
        ENDDO

!*          6.2   INVERTING THE BLOCK MATRIX CONCERNING Q

        ILEN   =  KCOUNTQ (KOBS)
        IF(ILEN.NE.0)              THEN
          ZEPSCR = ZEPS * ILEN*ILEN
          IF(LDINV) CALL MATRIXIN(CLMETHOD,LLINCHK,
     &     POM1Q ,ILEN,ILENGP ,ZEPSCR)
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------

!        7.       RETURN
!                 ------
      RETURN
      END SUBROUTINE COMATP
