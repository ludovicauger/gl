SUBROUTINE EWGSABAL_NC(FACT1,SQ,STPS,SDIV,NFLEV,NSMAX,NMSMAX,KSPEC2G,CDFIC,ELON1, &
     & ELAT1,ELON2,ELAT2,ELON0,ELAT0,NDGL,NDLON,NDGUX,NDLUX,KCASES,KSTART,KHOUR)
  
  !**** *EWGSABAL_NC*  - 
  !                 FROM EWGSABAL
  
  !     Purpose.
  !     --------
  !        Write balance part (spectral Kp) of B-Matrix for a LAM

  !**   Interface.
  !     ----------
  !        *CALL* *EWGSABAL_NC*

  !     Method.
  !     -------
  !        write to NETCDF file the following arrays :
  !              fact1 = vor->vor horizontal diagonal
  !              sdiv = n-set of      divu->divb      vertical operators.
  !              stps = n-set of        Pb->(T,lnps)b vertical operators,
  !                 and n-set of      divu->(T,lnps)b vertical operators.
  !              sq   = n-set of        Pb->qb        vertical operators,
  !                     n-set of      divu->qb        vertical operators,
  !                 and n-set of (T,lnps)u->qb        vertical operators.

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
  INTEGER(KIND=JPIM), INTENT(IN) :: NFLEV,NSMAX,NMSMAX,KSPEC2G
  REAL(KIND=JPRB),    INTENT(IN) :: FACT1(KSPEC2G)
  REAL(KIND=JPRB),    INTENT(IN) :: SQ(NFLEV  ,3*NFLEV+1,0:NSMAX)
  REAL(KIND=JPRB),    INTENT(IN) :: STPS(NFLEV+1,2*NFLEV  ,0:NSMAX)
  REAL(KIND=JPRB),    INTENT(IN) :: SDIV(NFLEV,NFLEV,0:NSMAX)
  CHARACTER(LEN=*),   INTENT(IN) :: CDFIC
  REAL(KIND=JPRB),    INTENT(IN) :: ELON1,ELAT1,ELON2,ELAT2,ELON0,ELAT0
  INTEGER(KIND=JPIM), INTENT(IN) :: NDGL,NDLON,NDGUX,NDLUX,KCASES
  INTEGER(KIND=JPIM), INTENT(IN) :: KSTART, KHOUR
  !       --------------------------------------------------
  INTEGER(KIND=JPIM) :: NFLEVP1, NSMAXP1
  INTEGER(KIND=JPIM) :: NCID
  INTEGER(KIND=JPIM) :: NFLEV_ID, NFLEVP1_ID, NSMAX_ID, NSMAXP1_ID, KSPEC2G_ID
  INTEGER(KIND=JPIM) :: FACT1_ID, SDIV_PB_ID,STPS_PB_ID,STPS_DIVU_ID
  INTEGER(KIND=JPIM) :: SQ_PB_ID, SQ_DIVU_ID, SQ_TPSU_ID
  CHARACTER(LEN=10) :: CLID
  CHARACTER(LEN=70) :: CLCOM
  REAL(KIND=JPRB) :: ZPRESNFLEVP1
  INTEGER(KIND=JPIM) :: JJ,JK,JN

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !     ----------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EWGSABAL_NC',0,ZHOOK_HANDLE)
  !       --------------------------------------------------
  PRINT*,'====> EWGSABAL_NC'

  !      Write GSA file header
  PRINT*,'EWGSABAL_NC: Writing out balance operators on NETCDF file ',TRIM(CDFIC)//".nc"
  CALL NCERR(nf90_create(TRIM(CDFIC)//".nc",nf90_clobber,NCID))
  
  CLID='ALADIN98'
  PRINT*,' ID=',clid
  CALL NCERR(nf90_put_att(NCID,nf90_global,'ID',TRIM(CLID)))

  CLCOM=' Balanced statistics for a LAM, after L. Berre 1998'
  PRINT*,'COMMENT=',CLCOM
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'COMMENT',TRIM(CLCOM)))

  !        WMO centre, YYMMDD date, HHMMSS time, INBSET
  !        centre=98->ECMWF
  !        centre=85->Meteo-France
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'WMO_CENTRE',85))
  !* check netcdf to see how date is encoded ? (not done)
  ! WRITE(NCID) 85,KSTART,KHOUR*10000,8

  !       Write GSA set 1 : model geometry
  !       --------------------------------------------------
  PRINT*,'EWGSABAL_NC: writing a set of model geometry'
  CALL NCERR(NF90_PUT_ATT(NCID,NF90_GLOBAL,'KCASES',KCASES))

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
  
  !       Define dimensions
  !       --------------------------------------------------
  PRINT*,'EWGSABAL_NC: Define dimensions'
  NSMAXP1=NSMAX+1
  NFLEVP1=NFLEV+1
  CALL NCERR(NF90_DEF_DIM(NCID,'NFLEV',NFLEV,NFLEV_ID))
  CALL NCERR(NF90_DEF_DIM(NCID,'NFLEVP1',NFLEVP1,NFLEVP1_ID))
  CALL NCERR(NF90_DEF_DIM(NCID,'NSMAXP1',NSMAXP1,NSMAXP1_ID))
  CALL NCERR(NF90_DEF_DIM(NCID,'KSPEC2G',KSPEC2G,KSPEC2G_ID))
  
  !       Define variables
  !       --------------------------------------------------
  PRINT*,'EWGSABAL_NC: Define variables'
  CALL NCERR(NF90_DEF_VAR(NCID,'FACT1',NF90_DOUBLE,KSPEC2G_ID,FACT1_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'SDIV_PB',NF90_DOUBLE,(/NFLEV_ID,NFLEV_ID,NSMAXP1_ID/),SDIV_PB_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'STPS_PB',NF90_DOUBLE,(/NFLEVP1_ID,NFLEV_ID,NSMAXP1_ID/),STPS_PB_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'STPS_DIVU',NF90_DOUBLE,(/NFLEVP1_ID,NFLEV_ID,NSMAXP1_ID/),STPS_DIVU_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'SQ_PB',NF90_DOUBLE,(/NFLEV_ID,NFLEV_ID,NSMAXP1_ID/),SQ_PB_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'SQ_DIVU',NF90_DOUBLE,(/NFLEV_ID,NFLEV_ID,NSMAXP1_ID/),SQ_DIVU_ID))
  CALL NCERR(NF90_DEF_VAR(NCID,'SQ_TPSU',NF90_DOUBLE,(/NFLEV_ID,NFLEVP1_ID,NSMAXP1_ID/),SQ_TPSU_ID))
  CALL NCERR(NF90_ENDDEF(NCID))
  
  !       Write GSA set 2 : fact1
  !       --------------------------------------------------
  PRINT*,' writing a set of (1) Pb/vor spectral diagonal ',         &
       & 'at T',NSMAX,' (nspec2=',KSPEC2G,')' 
  CALL NCERR(NF90_PUT_VAR(NCID,FACT1_ID,FACT1))

  !      Write GSA set 3 : sdiv
  !       --------------------------------------------------
  PRINT*,' writing a set of vert divb/Pb balance blocks at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,SDIV_PB_ID,SDIV(1:NFLEV,1:NFLEV,0:NSMAX)))

  !      Write GSA set 4 : stps, Tpsb<-Pb part
  !       --------------------------------------------------
  PRINT*,' writing a set of vert Tpsb/Pb balance blocks at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,STPS_PB_ID,STPS(1:NFLEVP1,1:NFLEV,0:NSMAX)))

  !      Write GSA set 5 : stps, Tpsb<-divu part
  !       --------------------------------------------------
  PRINT*,' writing a set of vert Tpsb/divu bal blocks at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,STPS_DIVU_ID,STPS(1:NFLEVP1,NFLEVP1:(2*NFLEV),0:NSMAX)))

  !      Write GSA set 6 : sq, qb<-Pb part
  !       --------------------------------------------------
  PRINT*,' writing a set of vert qb/Pb balance blocks at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,SQ_PB_ID,SQ(1:NFLEV,1:NFLEV,0:NSMAX)))

  !      Write GSA set 7 : sq, qb<-divu part
  !       --------------------------------------------------
  PRINT*,' writing a set of vert qb/divu balance blocks at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,SQ_DIVU_ID,SQ(1:NFLEV,NFLEVP1:(2*NFLEV),0:NSMAX)))

  !      Write GSA set 8 : sq, qb<-Tpsu part
  !       --------------------------------------------------
  PRINT*,' writing a set of vert qb/Tpsu balance blocks at T',nsmax
  CALL NCERR(NF90_PUT_VAR(NCID,SQ_TPSU_ID,SQ(1:NFLEV,(2*NFLEV+1):(3*NFLEV+1),0:NSMAX)))

  !                  Close
  !       --------------------------------------------------
  CALL NCERR(NF90_CLOSE(NCID))
  
  PRINT*,'<==== EWGSABAL_NC'
  !       --------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('EWGSABAL_NC',1,ZHOOK_HANDLE)
  !       --------------------------------------------------
END SUBROUTINE EWGSABAL_NC

!------------------------------------------------------------------------------------------------------
!**** *NCERR* - NetCDF error message
!
!     Purpose. Print NetCDF error message and abort
!
!     --------
!     Interface. CALL NCERR(...)
!     ----------
!     Author :
!     --------
!      Benjamin Ménétrier, April 2017
!
!     Modifications :
!     ---------------
!     ------------------------------------------------------------------

SUBROUTINE NCERR(INFO)

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE NETCDF
  
  IMPLICIT NONE
  !     ------------------------------------------------------------------
  INTEGER(KIND=JPIM),INTENT(IN) :: INFO
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('NCERR',0,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
  !* Check status
  IF (INFO/=NF90_NOERR) CALL ABOR1('NetCDF error: '//TRIM(NF90_STRERROR(INFO)))
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('NCERR',1,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
END SUBROUTINE NCERR
