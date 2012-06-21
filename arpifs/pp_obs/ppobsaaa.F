      SUBROUTINE PPOBSAAA(CDPAR,KSET,KMXLEN,KCOUNT,PRESO,
     &                    PRESH,PRESF,PXP,PXPD,PCLWF,PCIWF,PCCF,
     &                    PCLWPP,PCIWPP,PCCPP,PTCCPP,
     &                    PRESH5,PRESF5,PXP5,PXPD5,PCLWF5,PCIWF5,PCCF5)

!**** PPOBSAAA - ADJOINT OF POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!        CALL PPOBSAAA(CDPAR,KSET,KMXLEN,KCOUNT,PRESO,
!    O                 PRESH,PRESF,PXP,PXPD,PCLWF,PCIWF,PCCF,
!    I                 PCLWPP,PCIWPP,PCCPP,PTCCPP,
!    R                 PRESH5,PRESF5,PXP5,PXPD5,PCLWF5,PCIWF5,PCCF5)
!     WHERE CDPAR   : POST-PROCESSING PARAMETER
!           KSET    : OBS. SET NUMBER
!           KMXLEN  : SET LENGTH
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PRESO   : OBSERVED PRESSURES
!           PRESH   : GRAD. WITH RESPECT TO HALF LEVELS
!           PRESF   : GRAD. WITH RESPECT TO FULL LEVELS
!           PXP     : GRAD. WITH RESPECT TO PXP5
!           PXPD    : ..................... PXPD5
!           PCLWF   :            "          CLW     "
!           PCIWF   :            "          CIW     "
!           PCCF    :            "          CC      "
!           PCLWPP  :            "          CLW      "
!           PCIWPP  :            "          CIW      "
!           PCCPP   :            "          CC       "
!           PTCCPP  :            "          TCC      "
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PXP5    : INTERMMEDITE ARRAY
!           PXPD5   : ..................
!           PCLWF5  : CLW AT MODEL FULL LEVELS
!           PCIWF5  : CIW AT MODEL FULL LEVELS
!           PCCF5   : CC AT MODEL FULL LEVELS

!        PPOBSAAA IS CALLED FROM UPPERAIR AND TOVCLR.


!**   METHOD
!     ------


!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPCCAD  - ADJOINT OF PPCC
!        PPCLWAD -      "     PPCLW
!        PPTCCAD -      "     PPTCC

!**   MODIFICATIONS
!     -------------
!     E.Andersson 97-11-14 : GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMMVO   , ONLY :
     &            LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC   
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT LOGICAL(L)
      CHARACTER*3 CDPAR
      REAL
     & PRESO   (KMXLEN,NMXNVO      ),ZLNPRESO(KMXLEN,NMXNVO      )
     & ,PRESH5  (KMXLEN,0:NFLEVG    ),PRESF5  (KMXLEN,  NFLEVG    )
     & ,PXP5    (KMXLEN,0:NFLEVG,NPPM),PXPD5   (KMXLEN,0:NFLEVG,NPPM)
      REAL, DIMENSION(KMXLEN,0:NFLEVG) ::
     &      PCLWF5,PCIWF5,PCCF5
      REAL, DIMENSION(KMXLEN,  NFLEVG) ::
     &      PCLWF ,PCIWF ,PCCF
      REAL, DIMENSION(KMXLEN,  NMXNVO) ::
     &      PCLWPP,PCIWPP,PCCPP,PTCCPP
      REAL
     & ZGRAX1  (KMXLEN,0:NFLEVG    ),ZGRAX2  (KMXLEN,0:NFLEVG    )
     & ,PRESH   (KMXLEN,0:NFLEVG    ),PRESF   (KMXLEN,  NFLEVG    )
     & ,PXP     (KMXLEN,0:NFLEVG,NPPM),PXPD    (KMXLEN,0:NFLEVG,NPPM)
      INTEGER
     & KCOUNT(KMXLEN),ILEVB (KMXLEN*NMXNVO*NPPM)
      LOGICAL
     & LLBELO(KMXLEN,NMXNVO),LLBELS(KMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO       ),LLBLES(NMXNVO       )
!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------


!*          1.1   PREPARATION


!*          1.1.1 MAX. NO. OF LEVELS

      ILEN=MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 2

      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED)
!                 PRESSURES

      IF(CDPAR.EQ.'CC' .OR. CDPAR.EQ.'CLW' .OR. CDPAR.EQ.'CIW') THEN
        CALL PPFLEV(KMXLEN,1,ILEN,NFLEVG,IMXCNT,
     &   PRESO,PRESH5,PRESF5,
     &   ILEVB,
     &   LLBELO,LLBELS,LLBLOW,LLBLES)
      ENDIF

!*          1.1.3 ZERO GRADIENTS

      DO JLEV=0,NFLEVG
        DO JOBS=1,ILEN
          ZGRAX1(JOBS,JLEV)=0.
          ZGRAX2(JOBS,JLEV)=0.
        ENDDO
      ENDDO

!*          1.1.4 LN OF OBS. PRESSURES

      IF(CDPAR.EQ.'CC' .OR. CDPAR.EQ.'CLW' .OR. CDPAR.EQ.'CIW') THEN
        DO JLEVP=1,IMXCNT
          DO JL=1,ILEN
            ZLNPRESO(JL,JLEVP)=LOG(PRESO(JL,JLEVP))
          ENDDO
        ENDDO
      ENDIF

!*          1.2   CLOUD COVER CONTRIBUTION

      IF(CDPAR.EQ.'CC') THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMCC)
     &   CALL ABOR1('ERROR PPOBSAAA: CC REQUIRES LGOMCC')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMCC)
     &   CALL ABOR1('ERROR PPOBSAAA: CC REQUIRES LGSMCC')

        CALL PPCCAD(KMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,ZGRAX1,
     &   PCCPP,
     &   PXP5,PXPD5,PCCF5)

!*          1.2.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PCCF  (JOBS,JLEV) = PCCF  (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.3   CLOUD LIQUID WATER CONTRIBUTION

      ELSEIF(CDPAR.EQ.'CLW')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMCLW)
     &   CALL ABOR1('ERROR PPOBSAAA: CLW REQUIRES LGOMCLW')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMCLW)
     &   CALL ABOR1('ERROR PPOBSAAA: CLW REQUIRES LGSMCLW')

        CALL PPCLWAD(KMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,ZGRAX1,
     &   PCLWPP,
     &   PXP5,PXPD5,PCLWF5)

!*          1.3.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PCLWF  (JOBS,JLEV) = PCLWF  (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.4   CLOUD ICE CONTRIBUTION (USE PPCLWAD for now)

      ELSEIF(CDPAR.EQ.'CIW')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMCIW)
     &   CALL ABOR1('ERROR PPOBSAAA: CIW REQUIRES LGOMCIW')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMCIW)
     &   CALL ABOR1('ERROR PPOBSAAA: CIW REQUIRES LGSMCIW')

        CALL PPCLWAD(KMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,ZGRAX1,
     &   PCIWPP,
     &   PXP5,PXPD5,PCIWF5)

!*          1.4.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PCIWF  (JOBS,JLEV) = PCIWF  (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO


!*          1.5   TOTAL CLOUD COVER CONTRIBUTION

      ELSEIF(CDPAR.EQ.'TCC')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.LGOMCC)
     &   CALL ABOR1('ERROR PPOBSAAA: TCC REQUIRES LGOMCC')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.LGSMCC)
     &   CALL ABOR1('ERROR PPOBSAAA: TCC REQUIRES LGSMCC')
        WRITE(NULERR,'('' *** ERROR IN PPOBSAAA: TOTAL CLOUD'',
     &   '' COVER OPERATOR NOT DONE YET '')')
        CALL ABOR1('ERROR PPOBSAAA: PPTCCAD DOES NOT EXIST')

!        CALL PPTCCAD(KMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,
!    C                PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
!    O                PXP,PXPD,ZGRAX1,
!    I                PTCCPP,
!    R                PXP5,PXPD5,PCCF5)

!*          1.5.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,ILEN
            PCCF   (JOBS,JLEV) = PCCF   (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.6   UNKNOWN PARAMETER

      ELSE
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSAAA: REQUESTED PARAMETER')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAAA
