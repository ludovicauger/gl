      SUBROUTINE SUALCAN
!****-------------------------------------------------------------------
!**** *SUALCAN* - Allocate additional space for analysis grid.
!****  -------  - Allocate space for diagnostic fields.
!****           - Compute the absolute address for each field
!****
!**** Authors:    C.Blondin 90-91,  P.MOLL 93,  V.CASSE 05/93,08/94
!****-------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMGEM   , ONLY : NBDYSZ
      USE YOMLUN   , ONLY : NULOUT
      USE QALORI   , ONLY : QCAGUE   ,QCAOBS
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI   ,RSGSST

      IMPLICIT LOGICAL (L)

!**---------------------------------------------------------------------
!**      1.    ALLOCATE SPACE FOR ARRAYS.
!**            -------------------------

      IF (NCONF/100.NE.7) RETURN

      ALLOCATE(QCAOBS(2,NOBTOT))
      ALLOCATE(QCAGUE(2,NBDYSZ))
      ALLOCATE(RSGSST(NBDYSZ))
      ALLOCATE(RSGPHI(NFLEVG,NBDYSZ))
      ALLOCATE(RSGHUM(NFLEVG,NBDYSZ))

      WRITE(NULOUT,9990)
     &     'QCAOBS    ',SIZE(QCAOBS    ),SHAPE(QCAOBS    )
      WRITE(NULOUT,9990)
     &     'QCAGUE    ',SIZE(QCAGUE    ),SHAPE(QCAGUE    )
      WRITE(NULOUT,9990)
     &     'RSGSST    ',SIZE(RSGSST    ),SHAPE(RSGSST    )
      WRITE(NULOUT,9990)
     &     'RSGPHI    ',SIZE(RSGPHI    ),SHAPE(RSGPHI    )
      WRITE(NULOUT,9990)
     &     'RSGHUM    ',SIZE(RSGHUM    ),SHAPE(RSGHUM    )

!**----------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUALCAN
