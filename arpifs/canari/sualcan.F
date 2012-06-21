      SUBROUTINE SUALCAN
!****-------------------------------------------------------------------
!**** *SUALCAN* - Allocate additional space for analysis grid.
!****  -------  - Allocate space for diagnostic fields.
!****           - Compute the absolute address for each field
!****
!**** Authors:    C.Blondin 90-91,  P.MOLL 93,  V.CASSE 05/93,08/94
!****-------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMLUN   , ONLY : NULOUT
      USE QALORI   , ONLY : QCAGUE   ,QCAOBS
      USE QAGPSF   , ONLY : RT2M5    ,RH2M5    ,RU10M5   ,RV10M5   ,
     &            RSGHUM   ,RSGPHI   ,RSGSST   ,RH2HIS
      USE QAETZS   , ONLY : ETPZSOL  ,ETAZSOL

      IMPLICIT LOGICAL (L)


!**---------------------------------------------------------------------
!**      1.    ALLOCATE SPACE FOR ARRAYS.
!**            -------------------------
!**

      IF (NCONF/100.NE.7) RETURN

      ALLOCATE(QCAOBS(2,NOBTOT))
      ALLOCATE(QCAGUE (2,NDLON,NDGL))
      ALLOCATE(RT2M5  (NDLON,NDGL))
      ALLOCATE(RH2M5  (NDLON,NDGL))
      ALLOCATE(RU10M5 (NDLON,NDGL))
      ALLOCATE(RV10M5 (NDLON,NDGL))
      ALLOCATE(ETPZSOL(NDLON,NDGL))
      ALLOCATE(ETAZSOL(NDLON,NDGL))
      ALLOCATE(RSGSST (NDLON,NDGL))
      ALLOCATE(RSGPHI (NDLON,NDGL,NFLEV))
      ALLOCATE(RSGHUM (NDLON,NDGL,NFLEV))
      ALLOCATE(RH2HIS (NDLON,NDGL))

      WRITE(NULOUT,9900)
      WRITE(NULOUT,9990)
     &     'QCAOBS    ',SIZE(QCAOBS    ),SHAPE(QCAOBS    )
      WRITE(NULOUT,9990)
     &     'QCAGUE    ',SIZE(QCAGUE    ),SHAPE(QCAGUE    )
      WRITE(NULOUT,9990)
     &     'RT2M5     ',SIZE(RT2M5     ),SHAPE(RT2M5     )
      WRITE(NULOUT,9990)
     &     'RH2M5     ',SIZE(RH2M5     ),SHAPE(RH2M5     )
      WRITE(NULOUT,9990)
     &     'RU10M5    ',SIZE(RU10M5    ),SHAPE(RU10M5    )
      WRITE(NULOUT,9990)
     &     'RV10M5    ',SIZE(RV10M5    ),SHAPE(RV10M5    )
      WRITE(NULOUT,9990)
     &     'ETPZSOL   ',SIZE(ETPZSOL   ),SHAPE(ETPZSOL   )
      WRITE(NULOUT,9990)
     &     'ETAZSOL   ',SIZE(ETAZSOL   ),SHAPE(ETAZSOL   )
      WRITE(NULOUT,9990)
     &     'RSGSST    ',SIZE(RSGSST    ),SHAPE(RSGSST    )
      WRITE(NULOUT,9990)
     &     'RSGPHI    ',SIZE(RSGPHI    ),SHAPE(RSGPHI    )
      WRITE(NULOUT,9990)
     &     'RSGHUM    ',SIZE(RSGHUM    ),SHAPE(RSGHUM    )
      WRITE(NULOUT,9990)
     &     'RH2HIS    ',SIZE(RH2HIS    ),SHAPE(RH2HIS    )

      RH2HIS(:,:) = 0.

!**----------------------------------------------------------------------
 9900 FORMAT(/,' ALLOCATION TABLEAUX SPECIAUX CANARI : ',/)
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUALCAN
