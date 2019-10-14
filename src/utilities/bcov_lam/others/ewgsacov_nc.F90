SUBROUTINE EWGSACOV_NC(PCV,PCD,PCT,PCQ,NFLEV,NSMAX,NMSMAX,            &
     & CDFIC,CDTYP,                                   &
     & ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0,           &
     & NDGL,NDLON,NDGUX,NDLUX,JPDAYS,KSTART,KHOUR)
  
  !**** *EWGSACOV_NC*  - 
  !                 FROM EWGSACOV

  !     Purpose.
  !     --------
  !        Write sets of vertical covariances of B-Matrix for a LAM

  !**   Interface.
  !     ----------
  !        *CALL* *EWGSACOV_NC*

  !     Method.
  !     -------

  !     Externals.
  !     ----------
  !     NETCDF

  !     Reference.
  !     ----------

  !     Author.
  !     -------
  !        Yann MICHEL  *Meteo-France*, July 2017.

  !     Modifications.
  !     --------------
  !     -------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE NETCDF

  IMPLICIT NONE
  !       --------------------------------------------------
  INTEGER(KIND=JPIM), INTENT(IN) :: KSTART, KHOUR
  INTEGER(KIND=JPIM), INTENT(IN) :: NMSMAX,NSMAX,NDGL,NDLON,NDGUX,NDLUX,NFLEV,JPDAYS  

  CHARACTER(LEN=*), INTENT(IN) :: CDFIC,CDTYP

  REAL(KIND=JPRB), INTENT(IN) :: ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0
  REAL(KIND=JPRB), INTENT(IN) :: PCV(NFLEV,NFLEV,0:NSMAX)
  REAL(KIND=JPRB), INTENT(IN) :: PCD(NFLEV,NFLEV,0:NSMAX)
  REAL(KIND=JPRB), INTENT(IN) :: PCQ(NFLEV,NFLEV,0:NSMAX)
  REAL(KIND=JPRB), INTENT(IN) :: PCT(NFLEV+1,NFLEV+1,0:NSMAX)

  !       --------------------------------------------------
  CHARACTER(LEN=10) :: CLID
  CHARACTER(LEN=70) :: CLCOM
  INTEGER(KIND=JPIM) :: NFLEVP1, NSMAXP1
  INTEGER(KIND=JPIM) :: NCID
  INTEGER(KIND=JPIM) :: NFLEV_ID, NFLEVP1_ID, NSMAX_ID, NSMAXP1_ID, KSPEC2G_ID
  INTEGER(KIND=JPIM) :: VOR_ID,DIVU_ID,TPSU_ID,QU_ID
  
  INTEGER(KIND=JPIM) :: JJ,JK,JN
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !       --------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EWGSACOV_NC',0,ZHOOK_HANDLE)
  !       --------------------------------------------------
  PRINT*,'====> EWGSACOV_NC'

  !                Write GSA file header
  PRINT*,'EWGASCOV_NC: Writing out ALADIN98 vertical covariances ',   &
       & 'on NETCDF file ',TRIM(CDFIC)//".nc"
  CALL NCERR(NF90_CREATE(TRIM(CDFIC)//".nc",NF90_CLOBBER,NCID))

  CLID='ALADIN98'
  PRINT*,' ID=',clid
  
  WRITE(NCID) CLID
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ID',TRIM(CLID)))
  
  CLCOM=' Balanced statistics for a LAM, after L. Berre 1998'
  PRINT*,' Comment=',clcom
  CALL NCERR(nf90_put_att(NCID,nf90_global,'COMMENT',TRIM(CLCOM)))

  !        WMO centre, YYMMDD date, HHMMSS time, INBSET
  !        centre=98->ECMWF
  !        centre=85->Meteo-France
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'WMO_CENTRE',85))

  !       Write GSA set 1 : model geometry
  !       --------------------------------------------------
  PRINT*,'EWGASCOV_NC:  writing a set of model geometry'
  !       GSA matrix : 1D matrix with the model geometry
  !       --------------------------------------------------
  !* geometry : reals (coordinates)
  !       --------------------------------------------------
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ELON1',ELON1))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ELON2',ELON2))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ELON0',ELON0))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ELAT1',ELAT1))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ELAT2',ELAT2))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'ELAT0',ELAT0))
  !* geometry : integers (grid dimensions)
  !       --------------------------------------------------
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'NDGL',NDGL))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'NDLON',NDLON))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'NDGUX',NDGUX))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'NDLUX',NDLUX))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'NSMAX',NSMAX))
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'NMSMAX',NMSMAX))

  !      Define dimensions
  !       --------------------------------------------------
  PRINT*,'EWGASCOV_NC: Define dimensions'
  NSMAXP1=NSMAX+1
  NFLEVP1=NFLEV+1
  CALL NCERR(NF90_DEF_DIM(NCID,'NFLEV',NFLEV,NFLEV_ID))
  CALL NCERR(NF90_DEF_DIM(NCID,'NFLEVP1',NFLEVP1,NFLEVP1_ID))
  CALL NCERR(NF90_DEF_DIM(NCID,'NSMAXP1',NSMAXP1,NSMAXP1_ID))

  !       Define variables
  !       --------------------------------------------------
  CALL NCERR(NF90_DEF_VAR(NCID,'VOR_VERTCOV',NF90_DOUBLE,(/NFLEV_ID,NFLEV_ID,NSMAXP1_ID/),VOR_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'DIVU_VERTCOV',NF90_DOUBLE,(/NFLEV_ID,NFLEV_ID,NSMAXP1_ID/),DIVU_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'TPSU_VERTCOV',NF90_DOUBLE,(/NFLEVP1_ID,NFLEVP1_ID,NSMAXP1_ID/),TPSU_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'QU_VERTCOV',NF90_DOUBLE,(/NFLEV_ID,NFLEV_ID,NSMAXP1_ID/),QU_ID))
  CALL NCERR(NF90_ENDDEF(NCID))
  
  !                 Write GSA set 2 : cov vor
  !       --------------------------------------------------
  PRINT*,' writing a set of vert vor/vor covs at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,VOR_ID,PCV(1:NFLEV,1:NFLEV,0:NSMAX)))

  !
  !                 Write GSA set 3 : cov divu
  !       --------------------------------------------------
  PRINT*,' writing a set of vert divu/divu covs at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,DIVU_ID,PCD(1:NFLEV,1:NFLEV,0:NSMAX)))
  
  !
  !                 Write GSA set 4 : cov Tpsu
  !       --------------------------------------------------
  PRINT*,' writing a set of vert Tpsu/Tpsu covs at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,TPSU_ID,PCT(1:NFLEVP1,1:NFLEVP1,0:NSMAX)))
  !
  !                  Write GSA set 5 : cov qu
  !       --------------------------------------------------
  PRINT*,' writing a set of vert qu/qu covs at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,QU_ID,PCQ(1:NFLEV,1:NFLEV,0:NSMAX)))
  
  !                  Close
  !       --------------------------------------------------
  CALL NCERR(NF90_CLOSE(NCID))
  
  PRINT*,'<==== EWGSACOV_NC'
  !       --------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EWGSACOV_NC',1,ZHOOK_HANDLE)
  !       --------------------------------------------------
END SUBROUTINE EWGSACOV_NC
