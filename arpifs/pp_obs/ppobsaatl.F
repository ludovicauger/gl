      SUBROUTINE PPOBSAATL (CDPAR,KSET,KMXLEN,KCOUNT,PRESO,
     &                      PRESH,PRESF,PXP,PXPD,PCLWF,PCCF,
     &                      PCLWPP,PCCPP,PTCCPP,
     &                      PRESH5,PRESF5,PXP5,PXPD5,PCLWF5,PCCF5)

!**** PPOBSAA - POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03
!     (TANGENT LINEAR VERSION - MIKE FISHER ECMWF)

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL PPOBSAATL (CDPAR,KSET,KCOUNT,PRESO,
!    I                   PRESH,PRESF,PXP,PXPD,PCLWF,PCCF,
!    O                   PCLWPP,PCCPP)
!    R                   PRESH5,PRESF5,PXP5,PXPD5,PCLWF5,PCCF5,
!     WHERE CDPAR    : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           KMXLEN  : SET LENGTH
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PRESO   : OBSERVED PRESSURES
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PXP5    : INTERMEDIATE ARRAY
!           PXPD5   : ..................
!           PCLWF5  : CLOUD LIQUID WATER AT MODEL FULL LEVELS
!           PCCF5   : CLOUD COVER AT MODEL FULL LEVELS
!           PRESH   : HALF LEVEL PRESSURES
!           PRESF   : FULL LEVEL PRESSURES
!           PXP     : INTERMEDIATE ARRAY
!           PXPD    : ..................
!           PCLWF   : CLOUD LIQUID WATER AT MODEL FULL LEVELS
!           PCCF    : CLOUD COVER AT MODEL FULL LEVELS
!           PCLWPP  : CLW      "
!           PCCPP   : CC       "
!           PTCCPP  : TCC      "

!        PPOBSAA IS CALLED FROM UPPERAIR AND TOVCLR.

!**   METHOD
!     ------

!        CALL TO AN APPROPIRIATE POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPFLEV  - FIND PRESSURE LEVEL UNDER SPECIFIED PRESSURES
!        PPCLW   - CLW       "
!        PPCC    - CC        "
!        PPTCC   - TCC       "

!**   MODIFICATIONS
!     -------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!        F. Veerse  : 97-11-10  PXPD5,PXPD dimensions

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMCST   , ONLY : R
      USE YOMOBSET , ONLY : MLNSET
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : NMXNVO

      IMPLICIT LOGICAL(L)
      CHARACTER
     & CDPAR*(*)
      REAL
     & PRESH5  (KMXLEN,0:NFLEVG    ),PRESF5  (KMXLEN,  NFLEVG    )
     & ,PXP5    (KMXLEN,0:NFLEVG,NPPM),PXPD5   (KMXLEN,0:NFLEVG,NPPM)
     & ,PCLWF5  (KMXLEN,0:NFLEVG    ),PCCF5   (KMXLEN,0:NFLEVG    )
     & ,PCLWPP  (KMXLEN,  NMXNVO    ),PCCPP   (KMXLEN,  NMXNVO    )
     & ,PTCCPP  (KMXLEN,  NMXNVO    )
      REAL
     & PRESO   (KMXLEN,NMXNVO      ),ZLNPRESO(KMXLEN,NMXNVO      )
     & ,PRESH   (KMXLEN,0:NFLEVG    ),PRESF   (KMXLEN,  NFLEVG    )
     & ,PXP     (KMXLEN,0:NFLEVG,NPPM),PXPD    (KMXLEN,0:NFLEVG,NPPM)
     & ,PCLWF   (KMXLEN,  NFLEVG    ),PCCF    (KMXLEN,  NFLEVG    )
      INTEGER
     & KCOUNT(KMXLEN),ILEVB (KMXLEN,NMXNVO,NPPM)
      LOGICAL
     & LLBELO(KMXLEN,NMXNVO),LLBELS(KMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO)       ,LLBLES(NMXNVO)
!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------


!*          1.1   PREPARATION


!*          1.1.1 MAX. NO. OF LEVELS

      IMXCNT = MAXVAL(KCOUNT(1:MLNSET(KSET)))
      IF(IMXCNT.EQ.0) GO TO 2

!*          1.1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED)
!                 PRESSURES

      IF(CDPAR.EQ.'CC' .OR. CDPAR.EQ.'CLW' )     THEN
        CALL PPFLEV(KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,
     &   PRESO,PRESH5,PRESF5,
     &   ILEVB,
     &   LLBELO,LLBELS,LLBLOW,LLBLES)
      ENDIF

!*          1.1.3 LN(P)

      IF(CDPAR.EQ.'CC' .OR. CDPAR.EQ.'CLW' )     THEN
        DO JLEVP=1,IMXCNT
          DO JL   =1,MLNSET(KSET)
            ZLNPRESO(JL,JLEVP)=LOG(PRESO(JL,JLEVP))
          ENDDO
        ENDDO
      ENDIF

!*          1.2   CLOUD COVER

      IF(CDPAR.EQ.'CC')     THEN
!        WRITE(NULOUT,'('' *** WARNING IN PPOBSAA: CLOUD COVER'',
!    1                  '' OPERATOR NOT DONE YET '')')
        CALL PPCCTL (KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,PCCF,
     &   PCCPP,
     &   PXP5,PXPD5,PCCF5)

!*          1.3   CLOUD LIQUID WATER

      ELSEIF(CDPAR.EQ.'CLW')     THEN
!        WRITE(NULOUT,'('' *** WARNING IN PPOBSAA: CLOUD LIQUID WATER'',
!    1                  '' OPERATOR NOT DONE YET '')')
        CALL PPCLWTL (KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,PCLWF,
     &   PCLWPP,
     &   PXP5,PXPD5,PCLWF5)

!*          1.4   TOTAL CLOUD COVER

      ELSEIF(CDPAR.EQ.'TCC')     THEN
!        WRITE(NULOUT,'('' *** WARNING IN PPOBSAA: TOTAL CLOUD COVER'',
!    1                  '' OPERATOR NOT DONE YET '')')
        CALL PPTCCTL (KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,PCCF,
     &   PTCCPP,
     &   PXP5,PXPD5,PCCF5)

!*          1.5   UNKNOWN PARAETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSAA'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAATL



