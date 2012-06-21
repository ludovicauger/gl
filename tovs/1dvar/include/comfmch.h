! COMMON BLOCK COMFMCH

! Brett Harris (Jun 97)
! Rose Munro (July 97) Changed to accomodate multiple satellite series and 
! subtype

      INTEGER ::                                   ! COMFMCH
     *  NFMCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED),
     *  KFMCHAN(JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED,  
     *  JPTCHAN_USED)                                        
      COMMON /COMFMCH/  NFMCHAN,KFMCHAN

