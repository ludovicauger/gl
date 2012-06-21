      SUBROUTINE PPOBSAZA(CDPAR,KSET,KCOUNT,PZO,
     &                    POROG,KSLCT,LDEXTLI,
     &                    PXZ,PXZD,PGEOPH,PGEOPF,PRESH,PRESF,PT,
     &                    PPPP,
     &                    PXZ5,PXZD5,PGEOPH5,PGEOPF5,PRESH5,PRESF5,
     &                    PT5)

!**** PPOBSAZA - POST-PROCESSING - ADJOINT

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        FIND OUT AN EQUIVALENT MODEL PARAMETER FOR A GIVEN OBSERVED.

!**   INTERFACE
!     ---------

!        CALL PPOBSAZA(CDPAR,KSET,KCOUNT,PZO,
!    C                 POROG,KSLCT,LDEXTLI,
!    O                 PXZ,PXZD,PGEOPH,PGEOPF,
!    I                 PPPP
!    R                 PXZ5,PXZD5,PGEOPH5,PGEOPF5)
!     WHERE CDPAR    : PARAMETER FOR POST-PROCESSING
!           KSET    : OBS. SET NUMBER
!           KCOUNT  : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           PZO     : OBSERVED HEIGHTS
!           POROG   : OROGRAPHY
!           KSLCT   : INTERPOLATION CHOICE
!           LDEXTLI : LINEAR EXTRAPOLATION BELOW MODEL'S SURFACE
!           PXZ     :
!           PXZD    :
!           PGEOPH  : HALF LEVEL GEOPOTENTIALS
!           PGEOPF  : FULL LEVEL GEOPOTENTIALS
!           PRESH   : HALF LEVEL PRESSURE
!           PRESF   : FULL LEVEL PRESSURE
!           PT      : TEMPERATURE
!           PPPP    : P (POST-PROCESSED)
!           PXZ5    :
!           PXZD5   :
!           PGEOPH5 : HALF LEVEL GEOPOTENTIALS
!           PGEOPF5 : FULL LEVEL GEOPOTENTIALS
!           PRESH5  : HALF LEVEL PRESSURE
!           PRESF5  : FULL LEVEL PRESSURE
!           PT5     : TEMPREATURE

!        PPOBSAZA IS CALLED FROM SURFACEO


!**   METHOD
!     ------

!        CALL TO AN APPROPIRIATE POST-PROCESSING ROUTINE

!**   EXTERNALS
!     ---------

!        PPZHLEV - FIND HEIGHT LEVEL UNDER SPECIFIED HEIGHTS
!        PPPSAD  - Ps POST-PROCESSING

!**   MODIFICATIONS
!     -------------
!     L. Isaksen  96-02-20 : NFLEV --> NFLEVG
!     E.Andersson 97-11-14 : GOM-variables more flexible

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMDIMO  , ONLY : NMXLEN
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET
      USE YOMLUN   , ONLY : NULERR
      USE YOMCMA   , ONLY : NMXNVO
      USE YOMMVO   , ONLY :
     &            LGOMT    ,LGOMQ    ,LGSMT    ,LGSMQ
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT LOGICAL(L)
      CHARACTER*3 CDPAR
      REAL
     & PZO     (NMXLEN,NMXNVO   )
     & ,PXZ5    (NMXLEN,0:NFLEVG,NPPM),PXZD5   (NMXLEN,0:NFLEVG,NPPM)
     & ,PXZ     (NMXLEN,0:NFLEVG,NPPM),PXZD    (NMXLEN,0:NFLEVG,NPPM)
     & ,PGEOPH5 (NMXLEN,0:NFLEVG     ),PGEOPF5 (NMXLEN,  NFLEVG     )
     & ,PGEOPH  (NMXLEN,0:NFLEVG     ),PGEOPF  (NMXLEN,  NFLEVG     )
     & ,PRESH5  (NMXLEN,0:NFLEVG     ),PRESF5  (NMXLEN,  NFLEVG     )
     & ,PRESH   (NMXLEN,0:NFLEVG     ),PRESF   (NMXLEN,  NFLEVG     )
     & ,PT5     (NMXLEN              )
     & ,PT      (NMXLEN              )
     & ,PPPP    (NMXLEN,  NMXNVO     ),POROG   (NMXLEN              )
      INTEGER
     & KCOUNT(NMXLEN),ILEVB (NMXLEN*NMXNVO*NPPM)
      LOGICAL
     & LLBELO(NMXLEN,NMXNVO),LLBELS(NMXLEN,NMXNVO)
     & ,LLBLOW(NMXNVO)       ,LLBLES(NMXNVO)

!*
!     ------------------------------------------------------------------

!        1.       POST-PROCESSING
!                 ---------------


!*          1.1   PREPARATION


!*          1.1.1 MAX. NO. OF LEVELS

      ILEN   = MLNSET(KSET)
      IMXCNT = MAXVAL(KCOUNT(1:ILEN))
      IF(IMXCNT.EQ.0) GOTO 2
      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1.2 FIND OUT HEIGHT LEVEL BELOW SPECIFIED (OBSERVED)
!                 HEIGHTS

      CALL PPZHLEV(NMXLEN,1,ILEN,NFLEVG,IMXCNT,
     &             PZO  ,PGEOPH5,PGEOPF5,
     &             ILEVB,
     &             LLBELO,LLBELS,LLBLOW,LLBLES)

!*          1.2   Ps COMPONENT

      IF(CDPAR.EQ.'PS')     THEN
        IF(IOBSTYPE.NE.NSATEM .AND. .NOT.(LGOMT.AND.LGOMQ))
     &   CALL ABOR1('ERROR PPOBSAZA: PS REQUIRES LGOMT AND LGOMQ')
        IF(IOBSTYPE.EQ.NSATEM .AND. .NOT.(LGSMT.AND.LGSMQ))
     &   CALL ABOR1('ERROR PPOBSAZA: PS REQUIRES LGSMT AND LGSMQ')

        LLEXTR = .TRUE.
        CALL PPPSAD(NMXLEN,1,ILEN,NFLEVG,IMXCNT,1,ILEVB,KSLCT,
     &   LDEXTLI,PZO,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,
     &   POROG,
     &   PGEOPH,PGEOPF,PXZ,PXZD,PRESH,PRESF,PT,
     &   PPPP,
     &   PGEOPH5,PGEOPF5,PXZ5,PXZD5,PRESH5,PRESF5,PT5)

!*          1.3   UNKNOWN PARAETER

      ELSE
        WRITE(NULERR,'('' *** REQUESTED PARAMETER='',A)') CDPAR
        CALL ABOR1('ERROR PPOBSAZA: REQUESTED PARAMETER')
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE PPOBSAZA
