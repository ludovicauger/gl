      SUBROUTINE PPOBSAZTL (CDPAR,KSET,KCOUNT,PZO,
     &                      POROG,KSLCT,LDEXTLI,
     &                      PXZ,PXZD,PGEOPH,PGEOPF,PRESH,PRESF,
     &                      PTSTAR,
     &                      PPPP,
     &                      PXZ5,PXZD5,PGEOPH5,PGEOPF5,PRESH5,PRESF5,
     &                      PTSTAR5)

!**** PPOBSAZ - POST-PROCESSING

!     D. VASILJEVIC          ECMWF           91-01-03
!     (Tangent linear version: Mike Fisher *ECMWF*)

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL PPOBSAZ(CDPAR,KSET,KCOUNT,PZO,
!    C               POROG,KSLCT,LDEXTLI,
!    I               PXZ5,PXZD5,PGEOPH5,PGEOPF5,
!    O               PPPP)
!     WHERE CDPAR    : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PZO     : OBSERVED HEIGHTS
!           POROG   : OROGRAPHY
!           KSLCT   : INTERPOLATION CHOICE
!           LDEXTLI : LINEAR EXTRAPOLATION BELOW MODEL'S SURFACE
!           PXZ5    : INTERMEDIATE ARRAY
!           PXZD5   : INTERMEDIATE ARRAY
!           PGEOPH5 : HALF LEVEL GEOPOTENTIALS
!           PGEOPF5 : FULL LEVEL GEOPOTENTIALS
!           PRESH5  : HALF LEVEL PRESSURES
!           PRESF5  : FULL LEVEL PRESSURES
!           PPPP    : P (POST-PROCESSED)

!        PPOBSAZ IS CALLED FROM SURFACEO


!**   METHOD
!     ------

!        CALL TO AN APPROPIRIATE POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPZHLEV - FIND HEIGHT LEVEL UNDER SPECIFIED HEIGHTS
!        PPPS    - Ps POST-PROCESSING

!**   MODIFICATIONS
!     -------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMCST   , ONLY : R
      USE YOMOBSET , ONLY : MLNSET
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCMA   , ONLY : NMXNVO

      IMPLICIT LOGICAL(L)
      CHARACTER
     & CDPAR*(*)
      REAL
     & PZO     (NMXLEN,NMXNVO       )
     & ,PXZ5    (NMXLEN,0:NFLEVG,NPPM),PXZD5   (NMXLEN,0:NFLEVG,NPPM)
     & ,PGEOPH5 (NMXLEN,0:NFLEVG     ),PGEOPF5 (NMXLEN,  NFLEVG     )
     & ,PRESH5  (NMXLEN,0:NFLEVG     ),PRESF5  (NMXLEN,  NFLEVG     )
     & ,PPPP    (NMXLEN, NMXNVO      ),POROG   (NMXLEN              )
     & ,PTSTAR5 (NMXLEN              )
      REAL
     & PXZ    (NMXLEN,0:NFLEVG,NPPM ),PXZD   (NMXLEN,0:NFLEVG,NPPM)
     & ,PGEOPH (NMXLEN,0:NFLEVG      ),PGEOPF (NMXLEN,  NFLEVG     )
     & ,PRESH  (NMXLEN,0:NFLEVG      ),PRESF  (NMXLEN,  NFLEVG     )
     & ,PTSTAR (NMXLEN              )
      INTEGER
     & KCOUNT  (NMXLEN              ),ILEVB   (NMXLEN, NMXNVO,NPPM)
      LOGICAL
     & LLBELO(NMXLEN,   NMXNVO      ),LLBELS  (NMXLEN, NMXNVO     )
     & ,LLBLOW(          NMXNVO      ),LLBLES  (        NMXNVO     )

!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------


!*          1.1   PREPARATION


!*          1.1.1 MAX. NO. OF LEVELS

      IMXCNT = MAXVAL(KCOUNT(1:MLNSET(KSET)))
      IF(IMXCNT.EQ.0) GOTO 2

!*          1.1.2 FIND OUT HEIGHT LEVEL BELOW SPECIFIED (OBSERVED)
!                 HEIGHTS

      CALL PPZHLEV(NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,
     &             PZO  ,PGEOPH5,PGEOPF5,
     &             ILEVB,
     &             LLBELO,LLBELS,LLBLOW,LLBLES)

!*          1.2   Ps COMPONENT

      IF(CDPAR.EQ.'PS')     THEN
        LLEXTR = .TRUE.
        CALL PPPSTL (NMXLEN,1,MLNSET(KSET),NFLEVG,IMXCNT,1,ILEVB,KSLCT,
     &   LDEXTLI,PZO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,
     &   POROG,
     &   PGEOPH,PGEOPF,PXZ,PXZD,PRESH,PRESF,PTSTAR,
     &   PPPP,
     &   PGEOPH5,PGEOPF5,PXZ5,PXZD5,PRESH5,PRESF5,PTSTAR5)

!*          1.3   UNKNOWN PARAETER

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPOBSAZ'')')
        WRITE(NULOUT,'('' *** REQUESTED PARAMETER='',A)') CDPAR
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAZTL
