! COMMON BLOCK COM1DCH

! Brett Harris (Jun 97)
! Rose Munro  (July 97) Changed to include multiple satellite series, 
! id and subtype 

      INTEGER ::                                                      ! COM1DCH
     * N1DCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED,JPTTYPS),
     * K1DCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED,JPTTYPS,
     * JPTCHAN_USED)
      COMMON /COM1DCH/  N1DCHAN,K1DCHAN

