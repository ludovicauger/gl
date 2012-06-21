      SUBROUTINE PPOBSAAA(CDPAR,KSET,KMXLEN,KCOUNT,PRESO,
     &                    PRESH,PRESF,PXP,PXPD,PCLWF,PCCF,
     &                    PCLWPP,PCCPP,PTCCPP,
     &                    PRESH5,PRESF5,PXP5,PXPD5,PCLWF5,PCCF5)

!**** PPOBSAAA - ADJOINT OF POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        FIND OUT A GRADIENT WITH RESPECT TO POST-PROCESSED VALUES.

!**   INTERFACE
!     ---------

!        CALL PPOBSAAA(CDPAR,KSET,KMXLEN,KCOUNT,PRESO,
!    O                 PRESH,PRESF,PXP,PXPD,PCLWF,PCCF,PTCCF,
!    I                 PCLWPP,PCCPP,PTCCPP,
!    R                 PRESH5,PRESF5,PXP5,PXPD5,PCLWF5,PCCF5)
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
!           PCCF    :            "          CC      "
!           PCLWPP  :            "          CLW      "
!           PCCPP   :            "          CC       "
!           PTCCPP  :            "          TCC      "
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PXP5    : INTERMMEDITE ARRAY
!           PXPD5   : ..................
!           PCLWF5  : CLW AT MODEL FULL LEVELS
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
     & PRESO   (KMXLEN,NMXNVO      ),ZLNPRESO(KMXLEN,NMXNVO      )
     & ,PRESH5  (KMXLEN,0:NFLEVG    ),PRESF5  (KMXLEN,  NFLEVG    )
     & ,PXP5    (KMXLEN,0:NFLEVG,NPPM),PXPD5   (KMXLEN,0:NFLEVG,NPPM)
     & ,PCLWF5  (KMXLEN,0:NFLEVG    ),PCCF5   (KMXLEN,0:NFLEVG    )
      REAL
     & ZGRAX1  (KMXLEN,0:NFLEVG    ),ZGRAX2  (KMXLEN,0:NFLEVG    )
     & ,PRESH   (KMXLEN,0:NFLEVG    ),PRESF   (KMXLEN,  NFLEVG    )
     & ,PXP     (KMXLEN,0:NFLEVG,NPPM),PXPD    (KMXLEN,0:NFLEVG,NPPM)
     & ,PCLWF   (KMXLEN,  NFLEVG    ),PCCF    (KMXLEN,  NFLEVG    )
     & ,PCLWPP  (KMXLEN,  NMXNVO    ),PCCPP   (KMXLEN,  NMXNVO    )
     & ,PTCCPP  (KMXLEN,  NMXNVO    )
      INTEGER
     & KCOUNT(KMXLEN),ILEVB (KMXLEN,NMXNVO,NPPM)
      LOGICAL
     & LLBELO(KMXLEN,NMXNVO),LLBELS(KMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO       ),LLBLES(NMXNVO       )
!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------


!*          1.1   PREPARATION


!*          1.1.1 MAX. NO. OF LEVELS

      IMXCNT = MAXVAL(KCOUNT(1:MLNSET(KSET)))

!*          1.1.2 FIND OUT PRESSURE LEVEL BELOW SPECIFIED (OBSERVED)
!                 PRESSURES

      IF(CDPAR.EQ.'CC' .OR. CDPAR.EQ.'CLW' )     THEN
        CALL PPFLEV(KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,
     &   PRESO,PRESH5,PRESF5,
     &   ILEVB,
     &   LLBELO,LLBELS,LLBLOW,LLBLES)
      ENDIF

!*          1.1.3 ZERO GRADIENTS

      DO JLEV=0,NFLEVG
        DO JOBS=1,KMXLEN
          ZGRAX1(JOBS,JLEV)=0.
          ZGRAX2(JOBS,JLEV)=0.
        ENDDO
      ENDDO

!*          1.1.4 LN OF OBS. PRESSURES

      IF(CDPAR.EQ.'CC' .OR. CDPAR.EQ.'CLW' )     THEN
        DO JLEVP=1,NMXNVO
          DO JL   =1,KMXLEN
            ZLNPRESO(JL,JLEVP)=LOG(PRESO(JL,JLEVP))
          ENDDO
        ENDDO
      ENDIF

!*          1.2   CLOUD COVER CONTRIBUTION

      IF(CDPAR.EQ.'CC')     THEN
!        WRITE(NULOUT,'('' *** WARNING IN PPOBSAAA: CLOUD COVER'',
!    1                  '' OPERATOR NOT DONE YET '')')
        CALL PPCCAD(KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,ZGRAX1,
     &   PCCPP,
     &   PXP5,PXPD5,PCCF5)

!*          1.2.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PCCF  (JOBS,JLEV) = PCCF  (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.3   CLOUD LIQUID WATER CONTRIBUTION

      ELSEIF(CDPAR.EQ.'CLW')     THEN
!        WRITE(NULOUT,'('' *** WARNING IN PPOBSAAA: CLOUD LIQUID'',
!    1                  '' WATER OPERATOR NOT DONE YET '')')
        CALL PPCLWAD(KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
     &   PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   PXP,PXPD,ZGRAX1,
     &   PCLWPP,
     &   PXP5,PXPD5,PCLWF5)

!*          1.3.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PCLWF  (JOBS,JLEV) = PCLWF  (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.4   TOTAL CLOUD COVER CONTRIBUTION

      ELSEIF(CDPAR.EQ.'TCC')     THEN
        WRITE(NULOUT,'('' *** WARNING IN PPOBSAAA: TOTOL CLOUD'',
     &   '' COVER OPERATOR NOT DONE YET '')')
!        CALL PPTCCAD(KMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,
!    C                PRESO,LLBELO,LLBELS,LLBLOW,LLBLES,
!    O                PXP,PXPD,ZGRAX1,
!    I                PTCCPP,
!    R                PXP5,PXPD5,PCCF5)

!*          1.4.1 ACCUMULATE THE GRADIENT

        DO JLEV = 1,NFLEVG
          DO JOBS = 1,MLNSET(KSET)
            PCCF   (JOBS,JLEV) = PCCF   (JOBS,JLEV) + ZGRAX1(JOBS,JLEV)
          ENDDO
        ENDDO

!*          1.5   UNKNOWN PARAMETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSAAA'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PPOBSAAA

