! COMMON BLOCK COMBCOR

! Brett Harris (Jun 97)
! Rose Munro (July 97) Modified to include multiple satellite series, id's
! and subtypes

      INTEGER :: NX(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED)
      REAL    :: BCCOEF(JPTCHAN,JPRED,JPTSERIES_USED,
     *           JPTSATID_USED,JPTSUBTYPE_USED)
      COMMON /COMBCOR/  BCCOEF, NX







