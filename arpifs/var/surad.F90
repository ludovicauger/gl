SUBROUTINE SURAD

!**** *SURAD  - Set up all the logistic for TOVS/SATEM cost function
!****           computation in the 3D VAR.

!     Purpose.
!     -------
!           Prepare the logistic parameters needed:
!     (1) For the radiative transfer model used in the computation of
!     TOVS radiances, and its adjoint;
!     (2) For the cost function computation in the radiance space:
!     these are basically the std deviations and correlation describing
!     the statistical structure of radiance errors.
!     (3) Same for SATEM thickness and PWC

!**   Interface.
!**   ---------
!**   *CALL* * SURAD *
!**         The common YOMTVRAD is an implicit output of SURAD because
!**         it contains all these logical parameters, which are needed
!**         in the observation operators for clear radiances (routines
!**         TOVCLR, RADTR and below..., and for thicknesses and PWC in
!**         routine SATEM.

!     Author: Jean Pailleux
!     Date  : 91-01-10

!     Externals.T

!     ----------
!              RTSETUP  - SET-UP ROUTINE OF THE RT-CODE
!              SUADVAR  - SET-UP ROUTINE FOR ADVAR
!              GETSATID - GET SATELLITE SERIES, ID'S AND SUBTYPES
!              MATRIXIN - MATRIX INVERSE

!     Modifications
!     -------------
!     Erik Andersson : 91-12-17 Use less chan. over land
!     Erik Andersson : 92-07-15 Thickness and PWC
!     Erik Andersson : 92-08-18 New version of RT-code
!     Erik Andersson : 92-09-17 SATEM thickn. vertical correlations
!     Erik Andersson : 93-03-18 Use SSU
!     Erik Andersson : 94-03-25 Optionally, use NESDIS above 100 hPa
!                               + reduced No of channels
!     Erik Andersson : 95-11-14 Deal with satellite ID in this routine
!                               only. Nowhere else!!
!     Heikki Jarvinen: 96-02-06 Setup ADVAR here
!     Per Unden      : 96-03-11 Set up default sat id:s when <2 present
!     Roger Saunders : 96-07-24 Restructure to allow more than 2 sats
!                               sat id part now done in GETSATID
!     Ph. Caille     : 96-10-08 Let SATEM Lannion in!
!     Erik Andersson : 96-10-16 Manage TOVS data usage through black list
!     Roger Saunders : 97-09-10 Added HIRS chan 8 for RTOVS
!     Rose Munro     : 97-11-26 Modified to accept multiple satellite
!                               series, id's and subtypes
!     Erik Andersson : 98-08-18 Moved TOVS allocations to SURAD
!     Erik Andersson : 98-08-18 TOVS control variable
!     Erik Andersson : 00-11-14 Satellite Data Groups and new Jo-Table
!     Jan Haseler    : 01-05-15 Real MDI for ERA40 satob method
!     Erik Andersson : 01-09-21 Allow RT-calculations for SATOBs
!     Antje Dethof   : 02-07-03 Add ozone sensors for MLS and ENVISAT
!     Antje Dethof   : 03-04-28 Tidy up JO-table entry for ozone data
!     G Kelly        : 03-11-23 rttov 8                                  
!     Dick Dee       : 03-10-22 Support variational bias correction
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMDIMO  , ONLY :        NDZLAY,  JPXVAR
USE YOMCT0   , ONLY :   LSCREEN  ,NPRINTLEV,LALLOPR
USE YOMCT0B  , ONLY : LECMWF
USE YOMVAR   , ONLY : LBGOBS   ,LVARBC
USE YOMVARBC , ONLY : YVARBC   ,NOBGROUP
USE YOMTVRAD , ONLY :    &
 & MNDZL    ,MDZLNH   ,MDZLNL   ,VDZCOR   ,OERRDZ   ,&
 & MNPWCL   ,MPWCLNH  ,MPWCLNL  ,NVALCHAN ,&
 & NJPPF    ,OERRPWCREL,&
 & ORERPWC  ,JPFLAY   ,JPSLAY   ,JPSRET   ,&
 & MSATDIM  ,MSUBDIM  ,MBSATID  ,CHSENSOR ,&
 & MNSERIES ,MNSATID  ,MNSUBTYPE,SATGRP_TABLE,NSATGRP,&
 & MKSERIES ,MKSATID  ,MKSUBTYPE,MBSUBTYPE,&
 & TVTSBGE_LAND,TVTSBGE_SEA,TVTSBGE_ICE,CHSERIES,&
 & NSATOBGRP,SATOBGRP_TABLE,&
 & MSENSOR_CHANCOUNT  ,MSENSOR_CHANOFFL, MXSENSOR  ,&
 & MSENSOR_HIRS,MSENSOR_MSU,MSENSOR_SSU,&
 & MSENSOR_AMSUA,MSENSOR_AMSUB,MSENSOR_SSMI
USE YOMOBS   , ONLY : LMFSCREEN
USE YOMCST   , ONLY : RG
USE YOMDB
USE YOMCOSJO , ONLY : JOT      ,NJOTTSZ  ,NJOTITEMS
USE YOMCOCTP , ONLY : NSATEM   ,CCMOOTP  ,NGTHRB   ,NSTRO3   ,NSSMI

IMPLICIT NONE

REAL(KIND=JPRB) :: ZVCODZ(JPSLAY,JPSLAY)&
 & ,ZERRDZ(JPSLAY,2*JPSRET)&
 & ,ZFCODZ(JPFLAY,JPFLAY)  
SAVE ZVCODZ
INTEGER(KIND=JPIM) :: IRET,INFO(1),ICDTYP,ICDTYP_LAST,IL,ISENSOR
INTEGER(KIND=JPIM) :: JCH,ICH_COUNT

INTEGER(KIND=JPIM) :: JISERIES,JISATID,JISUBTYPE  ! Counter variables
INTEGER(KIND=JPIM) :: ISERIES   ! Satellite series number
INTEGER(KIND=JPIM), ALLOCATABLE :: ISATIDLIST(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISAT(:,:)
LOGICAL :: LLP, LLABORT
INTEGER(KIND=JPIM) :: IPRT,I,ILAY,ILAYB,IDUM,ILEN,ISATID,&
 & IU,ISRCHEQ,IX,J,JGRP,JL1,JL2,JLAY,JLAYB,JRET,IS,ICH, &
 & ISATGRP_DIM
REAL(KIND=JPRB) :: ZM1,ZM12,ZM2,ZRR,ZDUM(200),ZINFO(1)
INTEGER(KIND=JPIM), PARAMETER :: JPNWMO=16
INTEGER(KIND=JPIM) :: ISATWMO(JPNWMO,2)
INTEGER(KIND=JPIM), PARAMETER :: JPNBGE_GRPS=6
INTEGER(KIND=JPIM), PARAMETER :: JPBGISATID(JPNBGE_GRPS)=(/ 206,206,206,205,205,246 /)
INTEGER(KIND=JPIM) :: JPBGSENSOR(JPNBGE_GRPS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
END INTERFACE

#include "abor1.intfb.h"
#include "csvarbc.intfb.h"
#include "getsatid.intfb.h"
#include "rtsetup.intfb.h"

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('SURAD',0,ZHOOK_HANDLE)
LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

ISATWMO(:,1)=(/702,703,704,705,708,706,707,200,201,202,203,204,205,206,207,208/)
ISATWMO(:,2)=(/  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 14, 15, 16, 17/)
JPBGSENSOR(:)=(/ MSENSOR_HIRS,MSENSOR_MSU,MSENSOR_SSU,MSENSOR_AMSUA,MSENSOR_AMSUB,MSENSOR_SSMI/)

!     ------------------------------------------------------------------

!*       1. SET UP LOGISTIC PARAMETRES FOR TOVS RAD COMPUTATIONS.
!           -----------------------------------------------------
!     Background errors for Ts retrieval at TOVS points,
!     used when having TOVS Ts as part of control variable.
TVTSBGE_LAND=5.0_JPRB         ! 1D-Var used 4.5 K
TVTSBGE_SEA =1.0_JPRB         ! 1.64 was used in 1D-Var
TVTSBGE_ICE =5.0_JPRB         ! 1D-Var used 4.5 K

!*    1.1 Call of GETSATID which is the routine setting up the
!*        satellite series, id's and subtypes which are in CMA
!*        Variables stored in ifs/module/YOMTVRAD

IRET = 0
NSATGRP=0
JOT(NSATEM)%size=0

!     1.1.1 ODB is asked to deliver a unique list of
!           satid, codetype and sensor, for obstype=satem.

CALL GSTATS(1784,0)
CALL GETDB('GETSATID', 0, IRET, INFO, 0, ZINFO,0,&
 & -1, -1, -1, -1, -1, -1)  
CALL GSTATS(1784,1)

!     1.1.2 The MOBSU-array may contain duplicates; one per PE
!           The duplicates are removed in this loop.
ILEN=0
IF(IRET > 0) THEN
  ILEN=1
  ICDTYP_LAST=MOBSU(ILEN,MDB_CODETYPE_AT_HDR)
ENDIF
DO J=2,IRET
  ICDTYP=MOBSU(J,MDB_CODETYPE_AT_HDR)
  IF(MOBSU(J,MDB_SATID_AT_SAT) /= MOBSU(ILEN,MDB_SATID_AT_SAT) .OR. &
     & ICDTYP                    /= ICDTYP_LAST .OR. &
     & MOBSU(J,MDBSSIA)          /= MOBSU(ILEN,MDBSSIA) ) THEN  
    ILEN=ILEN+1
    MOBSU(ILEN,MDB_SATID_AT_SAT)=MOBSU(J,MDB_SATID_AT_SAT)
    MOBSU(ILEN,MDB_AREATYPE_AT_HDR)    =MOBSU(J,MDB_AREATYPE_AT_HDR)
    MOBSU(ILEN,MDB_RETRTYPE_AT_HDR)    =MOBSU(J,MDB_RETRTYPE_AT_HDR)
    MOBSU(ILEN,MDB_INSTTYPE_AT_HDR)    =MOBSU(J,MDB_INSTTYPE_AT_HDR)
    MOBSU(ILEN,MDB_CODETYPE_AT_HDR)    =MOBSU(J,MDB_CODETYPE_AT_HDR)
    MOBSU(ILEN,MDBSSIA)         =MOBSU(J,MDBSSIA)
    ICDTYP_LAST                 =MOBSU(ilen,MDB_CODETYPE_AT_HDR)
  ENDIF
ENDDO
NSATGRP=ILEN

WRITE(IU,*)'SURAD: NSATGRP=',NSATGRP
IF (NSATGRP > 99) THEN
  WRITE(NULERR,*)'***PROGRAMMING ERROR IN SURAD: NSATGRP > 99'
  CALL ABORTDB('SURAD','NSATGRP > 99',NSATGRP)
ENDIF

IF(LBGOBS) THEN
  ISATGRP_DIM=NSATGRP+JPNBGE_GRPS
ELSE
  ISATGRP_DIM=NSATGRP
ENDIF

ALLOCATE(ISATIDLIST(MAX(ISATGRP_DIM+NSATOBGRP,1),2))
ISATIDLIST(:,:)=-9
ALLOCATE(SATGRP_TABLE(ISATGRP_DIM))
ALLOCATE(JOT(NSATEM)%jost(NSATGRP))
JOT(NSATEM)%size=NSATGRP
JOT(NSATEM)%name=CCMOOTP(NSATEM)
NJOTTSZ = NJOTTSZ + NSATGRP * (NJOTITEMS*JPXVAR)

LLABORT = .FALSE.
do j=1,ISATGRP_DIM
  IF( LBGOBS .and. (j > NSATGRP) ) THEN
   ISATID=JPBGISATID(j-NSATGRP )
   ICDTYP=NGTHRB
   ISENSOR=JPBGSENSOR(j-NSATGRP )
  ELSE
   ISATID=MOBSU(j,MDB_SATID_AT_SAT)
   ICDTYP=MOBSU(j,MDB_CODETYPE_AT_HDR)
   ISENSOR=MOBSU(j,MDBSSIA)
  ENDIF
  ISATIDLIST(j,1)=ISATID
  ISATIDLIST(j,2)=ICDTYP
  WRITE(IU,*) ' ISATIDLIST: ',j,ISATIDLIST(j,1),ISATIDLIST(j,2),ISENSOR

  SATGRP_TABLE(J)%bufrid   = ISATID
  SATGRP_TABLE(J)%codetype = ICDTYP
  SATGRP_TABLE(J)%sensor   = ISENSOR
  SATGRP_TABLE(J)%satgroup = j

  SATGRP_TABLE(J)%rtid         = -9
  SATGRP_TABLE(J)%rtseries     = -9
  SATGRP_TABLE(J)%rtsubtype    = -9
  SATGRP_TABLE(J)%rtid_ix      = -9
  SATGRP_TABLE(J)%rtseries_ix  = -9
  SATGRP_TABLE(J)%rtsubtype_ix = -9
  SATGRP_TABLE(J)%nrtchannels  = -9

  IF(ICDTYP /= NGTHRB .AND. ICDTYP /=NSSMI) THEN
    SATGRP_TABLE(J)%rtcoef_pos   = -9            ! No RT required
  ELSE
    SATGRP_TABLE(J)%rtcoef_pos=j

    IF (ISENSOR < 0 .OR. ISENSOR > MXSENSOR) THEN
      WRITE(IU,*)'***ERROR IN SURAD: ISENSOR=',ISENSOR,&
       & ' OUT OF RANGE IN SATGRP_TABLE(J): J,bufrid,codetype=',&
       & J,ISATID,ICDTYP
      LLABORT = .TRUE.
      CYCLE
    ENDIF
  ENDIF

enddo
IF (LLABORT) CALL ABORTDB('SURAD', 'ISENSOR(S) OUT OF RANGE', -1)

do j=1,NSATGRP
  ICDTYP=SATGRP_TABLE(J)%codetype
  ISATID = SATGRP_TABLE(J)%bufrid
  JOT(NSATEM)%jost(J)%codetype    = ICDTYP
  JOT(NSATEM)%jost(J)%cost(:)     = 0.0_JPRB
  JOT(NSATEM)%jost(J)%obserr(:)   = 0.0_JPRB
  JOT(NSATEM)%jost(J)%bgerr(:)    = 0.0_JPRB
  JOT(NSATEM)%jost(J)%count(:)    = 0
  JOT(NSATEM)%jost(J)%sname(1:32) = '                                '
  WRITE(JOT(NSATEM)%jost(J)%sname(12:16),'(I5)') SATGRP_TABLE(J)%bufrid  

! Ozone layer data
  IF(ICDTYP == NSTRO3) THEN
    JOT(NSATEM)%jost(J)%sname(1:8)='OZONE   '
    IX=ISRCHEQ(JPNWMO,ISATWMO(1,1),1,ISATID)
    IF(IX <= JPNWMO) THEN
      SATGRP_TABLE(J)%rtid=ISATWMO(IX,2)
    ELSE
      SATGRP_TABLE(J)%rtid=ISATID
    ENDIF
    WRITE(JOT(NSATEM)%jost(J)%sname(9:10),'(I2)') SATGRP_TABLE(J)%rtid
 
    JOT(NSATEM)%jost(J)%sname(18:24) = 'SENSOR='
    WRITE(JOT(NSATEM)%jost(J)%sname(25:28),'(I4)') SATGRP_TABLE(J)%sensor
    IF(SATGRP_TABLE(J)%sensor == 431) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=TOMS    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 624) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=SBUV    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 170) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=GOME    '
    ELSEIF(SATGRP_TABLE(J)%sensor == 386) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MLS     '
    ELSEIF(SATGRP_TABLE(J)%sensor == 161) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=MIPAS'
    ELSEIF(SATGRP_TABLE(J)%sensor == 172) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=GOMOS'
    ELSEIF(SATGRP_TABLE(J)%sensor == 175) THEN
      JOT(NSATEM)%jost(J)%sname(18:32) = 'SENSOR=SCIA'
    ENDIF 
  ENDIF
enddo

! List which AMV/SATOB satellites need RT calculations
DO J=1,NSATOBGRP
  IF(SATOBGRP_TABLE(J)%obs_oper == 'RT average') THEN
    IS=J+NSATGRP
    ISATIDLIST(IS,1)=SATOBGRP_TABLE(J)%bufrid
    ISATIDLIST(IS,2)=NGTHRB                   ! This is an expedient trick
    WRITE(IU,*) ' ISATIDLIST satob: ',IS,ISATIDLIST(IS,1),ISATIDLIST(IS,2)
  ENDIF
ENDDO

ILEN=SIZE(ISATIDLIST,DIM=1)
CALL GETSATID(ILEN,ISATIDLIST(1,1),ISATIDLIST(1,2))

!*    1.2 PRINT and fill in the SATGRP_TABLE
IF (ALLOCATED(ISATIDLIST)) DEALLOCATE(ISATIDLIST)

DO JISERIES = 1,MNSERIES
  ISERIES = MKSERIES(JISERIES)

  WRITE(IU,*) 'ASSIGNED ',CHSERIES(ISERIES),' SATELLITES',&
   & (MKSATID(JISERIES,JISATID),JISATID = 1, MNSATID(JISERIES))  
  WRITE(IU,*) 'ASSIGNED ',CHSERIES(ISERIES),' SUBTYPES',&
   & (MKSUBTYPE(JISERIES,JISUBTYPE),JISUBTYPE = 1,&
   & MNSUBTYPE(JISERIES))  

  DO JISUBTYPE = 1, MNSUBTYPE(JISERIES)
    DO JISATID = 1, MNSATID(JISERIES)

      DO J=1,ISATGRP_DIM
!       IF(LBGOBS .and. (j >  NSATGRP) ) THEN
!         SATGRP_TABLE(J)%rtid         = JPBGRTSATID(j-NSATGRP) ! Array removed
!         SATGRP_TABLE(J)%rtseries     = 1                   
!         IF( j == ISATGRP_DIM )SATGRP_TABLE(J)%rtseries = 2       
!         SATGRP_TABLE(J)%rtsubtype    = 3                                
!         IF( j == ISATGRP_DIM )SATGRP_TABLE(J)%rtsubtype    = 1
!         SATGRP_TABLE(J)%rtcoef_pos   = 1       
!         SATGRP_TABLE(J)%rtid_ix      = SATGRP_TABLE(J)%rtid 
!         SATGRP_TABLE(J)%rtseries_ix  = 1       
!         IF( j == ISATGRP_DIM )SATGRP_TABLE(J)%rtseries_ix = 2       
!         SATGRP_TABLE(J)%rtsubtype_ix = 3            
!         IF( j == ISATGRP_DIM )SATGRP_TABLE(J)%rtsubtype_ix = 1

!       ELSE

        IF(SATGRP_TABLE(J)%bufrid   == MBSATID(JISERIES,JISATID) .AND. &
           & SATGRP_TABLE(J)%codetype == MBSUBTYPE(JISERIES,JISUBTYPE)) THEN  

          SATGRP_TABLE(J)%rtid         = MKSATID(JISERIES,JISATID)
          SATGRP_TABLE(J)%rtseries     = MKSERIES(JISERIES)
          SATGRP_TABLE(J)%rtsubtype    = MKSUBTYPE(JISERIES,JISUBTYPE)
          SATGRP_TABLE(J)%rtid_ix      = JISATID
          SATGRP_TABLE(J)%rtseries_ix  = JISERIES
          SATGRP_TABLE(J)%rtsubtype_ix = JISUBTYPE

          IF(J<=NSATGRP) THEN
            ISENSOR=SATGRP_TABLE(J)%sensor
            JOT(NSATEM)%jost(J)%sname(1:8)=CHSERIES(ISERIES)(1:8)
            WRITE(JOT(NSATEM)%jost(J)%sname(9:10),'(I2)') &
             & SATGRP_TABLE(J)%rtid  
            JOT(NSATEM)%jost(J)%sname(18:24) = 'SENSOR='
            JOT(NSATEM)%jost(J)%sname(25:32) = CHSENSOR(ISENSOR)
          ENDIF
        ENDIF

!      ENDIF

      ENDDO
      
      DO J=1,NSATOBGRP
        IF(SATOBGRP_TABLE(J)%obs_oper == 'RT average' .AND. &
           & SATOBGRP_TABLE(J)%bufrid   == MBSATID(JISERIES,JISATID) ) THEN  

write(0,*)' surad debug rtset ',NSATOBGRP,J,SATOBGRP_TABLE(J)%rtid,SATOBGRP_TABLE(J)%rtseries,SATOBGRP_TABLE(J)%rtsubtype
          SATOBGRP_TABLE(J)%rtid       = MKSATID(JISERIES,JISATID)
          SATOBGRP_TABLE(J)%rtseries   = MKSERIES(JISERIES)
          SATOBGRP_TABLE(J)%rtsubtype  = MKSUBTYPE(JISERIES,JISUBTYPE)
          SATOBGRP_TABLE(J)%rtcoef_pos = -9    !  This needs setting properly!
        ENDIF
      ENDDO

    ENDDO
  ENDDO
ENDDO

IF(MNSERIES /= 0) CALL RTSETUP

DO J=1,ISATGRP_DIM
  ISENSOR=SATGRP_TABLE(J)%sensor
  IF(ISENSOR > MXSENSOR) CYCLE

  ICH_COUNT=MSENSOR_CHANCOUNT(ISENSOR)
  SATGRP_TABLE(J)%nrtchannels  = ICH_COUNT
  ALLOCATE(SATGRP_TABLE(J)%rtchan_list(ICH_COUNT))
  DO JCH=1,ICH_COUNT
    NVALCHAN(JCH,J) = JCH
    SATGRP_TABLE(J)%rtchan_list(JCH)=JCH
  ENDDO
ENDDO

!*          1.4 FIND OLD-STYLE SATEM SAT ID
IL=6
ALLOCATE(ISAT(IL,2))
ISAT(1:IL,1)=(/235,236,237,239,037,038/)
ISAT(1:IL,2)=(/ 10, 11, 12, 14, 12, 14/)
DO J=1,NSATGRP
  IX=ISRCHEQ(IL,ISAT(1,1),1,MOBSU(j,MDB_SATID_AT_SAT))
  IF(IX <= IL) THEN
    SATGRP_TABLE(J)%bufrid=ISAT(IX,1)
    SATGRP_TABLE(J)%rtid  =ISAT(IX,2)

    JOT(NSATEM)%jost(J)%sname(1:8)='SATEM   '
    WRITE(JOT(NSATEM)%jost(J)%sname(9:10),'(I2)') ISAT(IX,2)
  ENDIF
ENDDO

IF (ALLOCATED(ISAT)) DEALLOCATE(ISAT)

CALL GSTATS(1784,0)
CALL PUTDB('GETSATID', 0, IRET, INFO, 0, ZINFO, 0)
CALL GSTATS(1784,1)

IF (lvarbc) THEN

!* Establish link with control vector through yvarbc

  DO j = 1,nsatgrp
    ich_count = satgrp_table(j)%nrtchannels
    IF (ich_count > 0) THEN
      ALLOCATE (satgrp_table(j)%varbc_ix(ich_count))
      satgrp_table(j)%varbc_ix(1:ich_count) = 0.0_JPRB
    ENDIF
  ENDDO

! Loop over entries in yvarbc, and search satgrp_table for
! matching bufrid/sensor/channels

  DO i = 1,nobgroup
    DO j = 1,nsatgrp

      IF (yvarbc(i)%bufrid /= satgrp_table(j)%bufrid) cycle
      IF (yvarbc(i)%sensor /= satgrp_table(j)%sensor) cycle

      ich_count = satgrp_table(j)%nrtchannels
      IF (ich_count > 0) THEN
        isensor = satgrp_table(j)%sensor

        DO ich = 1,ich_count
          jch = satgrp_table(j)%rtchan_list(ich) - msensor_chanoffl(isensor)

          IF (yvarbc(i)%channl==jch) THEN  ! found a match!

            satgrp_table(j)%varbc_ix(ich) = i  ! establish the link

          ENDIF

        ENDDO

      ENDIF

    ENDDO
  ENDDO 

ENDIF

do j=1,NSATGRP
  WRITE(IU,'(1x,2A,8(/A,I7))')&
   & ' JOT-sname: ',JOT(NSATEM)%jost(min(j,NSATGRP))%sname,&
   & ' SATGRP_TABLE%satgroup: ',  SATGRP_TABLE(J)%satgroup,&
   & '             %codetype: ',  SATGRP_TABLE(J)%codetype,&
   & '             %bufrid: ',    SATGRP_TABLE(J)%bufrid,&
   & '             %sensor: ',    SATGRP_TABLE(J)%sensor,&
   & '             %rtid: ',      SATGRP_TABLE(J)%rtid,&
   & '             %rtsubtype: ', SATGRP_TABLE(J)%rtsubtype,&
   & '             %rtcoef_pos: ',SATGRP_TABLE(J)%rtcoef_pos,&
   & '             %rtseries: ',  SATGRP_TABLE(J)%rtseries    
  IF(SATGRP_TABLE(J)%nrtchannels > 0 ) THEN
    WRITE(IU,'(1x,1(A,I7,/),A,15(30I5/))')&
     & '            %nrtchannels: ',SATGRP_TABLE(J)%nrtchannels,&
     & '             %rtchan_list: ',SATGRP_TABLE(J)%rtchan_list(:)  
    IF (LVARBC) THEN
      IF (ANY(SATGRP_TABLE(J)%varbc_ix(:) /= 0)) THEN
        WRITE(IU,'(           A,30(16I5/))')&
         & '             %varbc_ix:  ',SATGRP_TABLE(J)%varbc_ix(:)  
      ENDIF
    ENDIF
  ENDIF
enddo

!*    1.3 Call of suadvar which is the routine setting up the
!*        constants for the radiative transfer code and calls
!*        to routines to set satellite specific parameters
!*        will handle multiple satellite series, satid's and
!*        subtypes etc

IF (MNSERIES /= 0) THEN
! The first two arguments should be removed from SUADVAR.
! Also the last one can be removed.
  CALL GSTATS(1954,0)
  IF(LSCREEN) CALL SUADVAR(IDUM,ZDUM,MSATDIM,MSUBDIM,MNSERIES,&
   & MNSATID,MNSUBTYPE,MKSERIES,MKSATID,MKSUBTYPE,NJPPF)  
  CALL GSTATS(1954,1)
ELSE
  WRITE(IU,*)'SURAD: NO SATEMS IN CMA'
ENDIF

!*    1.3.5 Bias parameter estimation: turn off GETBIAS air-mass
!           dependent bias correction, and handle cold start for
!           variational bias parameters

IF (lvarbc .AND. lscreen) CALL CSVARBC

!     ------------------------------------------------------------------
!*       2. SET UP LOGISTIC PARAMETRES FOR TOVS RAD COST FUNCTIONS
!           ------------------------------------------------------
!       If allocation has been done already, it means that this routine
!       has been called for a second time. RETURN.

IF(ALLOCATED(MNDZL)) GOTO 900

!*          2.0. TOVS ALLOCATIONS
IF(LLP) WRITE(IU,'('' SURAD ALLOCATION PRINTOUTS '')')

ALLOCATE(MNDZL  (NSATGRP))
IF(LLP)WRITE(IU,9) 'MNDZL    ',SIZE(MNDZL    ),SHAPE(MNDZL    )
ALLOCATE(MDZLNH (NDZLAY,NSATGRP))
IF(LLP)WRITE(IU,9) 'MDZLNH   ',SIZE(MDZLNH   ),SHAPE(MDZLNH   )
ALLOCATE(MDZLNL (NDZLAY,NSATGRP))
IF(LLP)WRITE(IU,9) 'MDZLNL   ',SIZE(MDZLNL   ),SHAPE(MDZLNL   )
ALLOCATE(VDZCOR (NDZLAY,NDZLAY,NSATGRP))
IF(LLP)WRITE(IU,9) 'VDZCOR   ',SIZE(VDZCOR   ),SHAPE(VDZCOR   )
ALLOCATE(OERRDZ (NDZLAY,2*JPSRET))
IF(LLP)WRITE(IU,9) 'OERRDZ   ',SIZE(OERRDZ   ),SHAPE(OERRDZ   )
ALLOCATE(MNPWCL (NSATGRP))
IF(LLP)WRITE(IU,9) 'MNPWCL   ',SIZE(MNPWCL   ),SHAPE(MNPWCL   )
ALLOCATE(MPWCLNH(NDZLAY,NSATGRP))
IF(LLP)WRITE(IU,9) 'MPWCLNH  ',SIZE(MPWCLNH  ),SHAPE(MPWCLNH  )
ALLOCATE(MPWCLNL(NDZLAY,NSATGRP))
IF(LLP)WRITE(IU,9) 'MPWCLNL  ',SIZE(MPWCLNL  ),SHAPE(MPWCLNL  )

!*          2.2  INTERCHANNEL CORRELATION MATRICES ARE NO LONGER SET
!*       3. SET UP LOGISTIC PARAMETRES FOR SATEM DZ COST FUNCTIONS
!           ------------------------------------------------------
!*          3.1. WHAT LAYERS TO USE.
!*               First French OI, then ECMWF and French 3D-Var.
IF(NDZLAY == JPFLAY) THEN
  DO JGRP = 1,NSATGRP
    MNDZL(JGRP) = NDZLAY
    MDZLNH(1:14,JGRP)=&
     & (/ 1000, 2000, 3000, 5000, 7000,10000,15000,20000,25000 &
     & ,30000,40000,50000,70000, 85000/)  
    MDZLNL(1:14,JGRP)=&
     & (/ 2000, 3000, 5000, 7000,10000,15000,20000,25000,30000 &
     & ,40000,50000,70000,85000,100000/)  
  ENDDO
ELSEIF(LECMWF) THEN
!*  Details of data usage decided by blacklist file
  DO JGRP = 1,NSATGRP
    MNDZL(JGRP)=JPSLAY
    MDZLNH(1:JPSLAY,JGRP) = (/ 1000, 3000, 5000,10000,30000,50000, 70000/)
    MDZLNL(1:JPSLAY,JGRP) = (/ 3000, 5000,10000,30000,50000,70000,100000/)
  ENDDO
ELSE
  IF ( LMFSCREEN ) THEN
    DO JGRP = 1,NSATGRP
      MNDZL(JGRP) = JPSLAY
      MDZLNH(1:JPSLAY,JGRP)=&
       & (/ 1000, 3000, 5000,10000,30000,50000, 70000/)  
      MDZLNL(1:JPSLAY,JGRP)=&
       & (/ 3000, 5000,10000,30000,50000,70000,100000/)  
    ENDDO
  ELSE
    DO JGRP = 1,NSATGRP
      IF(MOD(JGRP,2) /= 0) THEN
!*  SATEM over sea, all layers, French 3D-Var
        MNDZL(JGRP) = JPSLAY
        MDZLNH(1:JPSLAY,JGRP)=&
         & (/ 1000, 3000, 5000,10000,30000,50000, 70000/)  
        MDZLNL(1:JPSLAY,JGRP)=&
         & (/ 3000, 5000,10000,30000,50000,70000,100000/)  
      ELSE
!*  SATEM over land, three layers, French 3D-Var
        MNDZL(JGRP) = 3
        MDZLNH(1:3,JGRP)=(/ 1000, 3000, 5000/)
        MDZLNL(1:3,JGRP)=(/ 3000, 5000,10000/)
      ENDIF
    ENDDO
  ENDIF
ENDIF

IPRT=1000
IF(LECMWF) IPRT=1

WRITE(IU,*) ' NO. OF SATEM THICKNESS LAYERS TO BE USED: '
DO JGRP = 1,MIN(NSATGRP,IPRT)
  WRITE(IU,'(1x,2(A,I3),A,7(I4,A,I4,A))')&
   & ' NO: ',MNDZL(JGRP),' SatGroup: ',JGRP &
   & ,' LAYER: ',(MDZLNH(JLAY,JGRP)/100,'/'&
   & ,MDZLNL(JLAY,JGRP)/100,','&
   & ,JLAY=1,MNDZL(JGRP))  
  IF(MNDZL(JGRP) > NDZLAY) THEN
    CALL ABOR1('SURAD: TOO MANY SATEM LAYERS!')
  ENDIF
ENDDO

!*          3.2  VERTICAL CORRELATION MATRICES FOR DZ
!                CORRELATIONS TAKEN FROM OI (SUBROUTINE SETERR)
!*          3.20  JUST IDENTITY TO START WITH

VDZCOR(:,:,:) = 0.0_JPRB
DO JLAY = 1,NDZLAY
  VDZCOR(JLAY,JLAY,:) = 1.0_JPRB
ENDDO

!*          3.21  SATEM 7-LAYER CLEAR AIR VERTICAL CORRELATIONS
!         Partly disabled, because clear/N* and cloudy no longer exist /Erik

DATA &
 & ((ZVCODZ(I,J),I=JPSLAY,1,-1),J=JPSLAY,1,-1)/&
 & 1.00_JPRB, 0.22_JPRB,-0.18_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
 & 0.22_JPRB, 1.00_JPRB, 0.27_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
 & -0.18_JPRB, 0.27_JPRB, 1.00_JPRB,-0.16_JPRB, 0.16_JPRB, 0.00_JPRB, 0.00_JPRB,&
 & 0.00_JPRB, 0.00_JPRB,-0.16_JPRB, 1.00_JPRB, 0.00_JPRB, 0.15_JPRB, 0.00_JPRB,&
 & 0.00_JPRB, 0.00_JPRB, 0.16_JPRB, 0.00_JPRB, 1.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
 & 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.15_JPRB, 0.00_JPRB, 1.00_JPRB, 0.27_JPRB,&
 & 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.27_JPRB, 1.00_JPRB/  

!*          3.22  SATEM 7-LAYER CLOUDY AIR VERTICAL CORRELATIONS

!DATA &
! &((ZVCODZ(I,J,2),I=JPSLAY,1,-1),J=JPSLAY,1,-1)/&
! &1.00_JPRB, 0.22_JPRB,-0.34_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &0.22_JPRB, 1.00_JPRB, 0.22_JPRB,-0.25_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &-0.34_JPRB, 0.22_JPRB, 1.00_JPRB,-0.29_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &0.00_JPRB,-0.25_JPRB,-0.29_JPRB, 1.00_JPRB, 0.00_JPRB, 0.20_JPRB, 0.00_JPRB,&
! &0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 1.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.20_JPRB, 0.00_JPRB, 1.00_JPRB, 0.27_JPRB,&
! &0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.27_JPRB, 1.00_JPRB/

!*          3.23  SATEM 7-LAYER MICROWAVE VERTICAL CORRELATIONS

!DATA &
! &((ZVCODZ(I,J,3),I=JPSLAY,1,-1),J=JPSLAY,1,-1)/&
! &1.00_JPRB, 0.22_JPRB,-0.34_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &0.22_JPRB, 1.00_JPRB, 0.22_JPRB,-0.25_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &-0.34_JPRB, 0.22_JPRB, 1.00_JPRB,-0.29_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &0.00_JPRB,-0.25_JPRB,-0.29_JPRB, 1.00_JPRB, 0.00_JPRB, 0.20_JPRB, 0.00_JPRB,&
! &0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 1.00_JPRB, 0.00_JPRB, 0.00_JPRB,&
! &0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.20_JPRB, 0.00_JPRB, 1.00_JPRB, 0.27_JPRB,&
! &0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.00_JPRB, 0.27_JPRB, 1.00_JPRB/
 
!*          3.21  SATEM 14-LAYER VERTICAL CORRELATIONS (PROVISOIRE)

IF(NDZLAY == JPFLAY)THEN
  ZRR=0.2_JPRB
  WRITE(IU,*) '    '
  WRITE(IU,*) '  MATRICE DE CORRELATIONS VERTICALES D ERREUR ',&
   & ' D OBS POUR LES SATEMs '  
  WRITE(IU,*) '    '
  DO JL1=1,JPFLAY
    ZM1=LOG( SQRT( REAL( MDZLNL(JL1,1) * MDZLNH(JL1,1),JPRB)))
    DO JL2=1,JL1
      ZM2=LOG( SQRT( REAL( MDZLNL(JL2,1) * MDZLNH(JL2,1),JPRB)))
      ZM12=ABS(ZM1-ZM2)
      ZFCODZ(JL1,JL2)=EXP(-ZM12/ZRR)
      ZFCODZ(JL2,JL1)=ZFCODZ(JL1,JL2)
    ENDDO
    WRITE(0,1009) MDZLNH(JL1,1)/100,'-',MDZLNL(JL1,1)/100,&
     & (ZFCODZ(JL1,JL2),JL2=1,JL1)  
  ENDDO
  WRITE(IU,*) '    '
  WRITE(IU,1008) (MDZLNH(JL2,1)/100,JL2=1,JPFLAY)
  WRITE(IU,1008) (MDZLNL(JL2,1)/100,JL2=1,JPFLAY)
  WRITE(IU,*) '    '
ENDIF
1009 FORMAT(1X,I3,A1,I4,1X,14(1X,F4.2))
1008 FORMAT(10X,14(1X,I4))

!*          3.25  REPLACE WITH NUMBERS FROM DATA STATEMENT

DO JGRP = 1,NSATGRP
  DO JLAY = 1,MNDZL(JGRP)
    ILAY=JLAY
    DO JLAYB= 1,MNDZL(JGRP)
      ILAYB=JLAYB
      IF(NDZLAY == JPSLAY .OR. LSCREEN) THEN
        VDZCOR(JLAY,JLAYB,JGRP) = ZVCODZ(ILAY,ILAYB)
      ELSEIF(NDZLAY == JPFLAY)THEN
        VDZCOR(JLAY,JLAYB,JGRP) = ZFCODZ(ILAY,ILAYB)
      ENDIF
    ENDDO
  ENDDO
ENDDO

!*          3.3  SATEM DZ OBSERVATION ERRORS (In meters)
!                THESE WERE TAKEN FROM OI (SUBROUTINE SETERR) AND THEY
!                ARE SET HERE (NOT IN COH) BECAUSE THIS IS WHERE THE
!                SATEM LAYERS ARE DEFINED
!*               1 - NESDIS 7-LAYER CLEAR AIR ERRORS
!*               2 - NESDIS 7-LAYER CLOUDY ERRORS
!*               3 - NESDIS 7-LAYER MICROWAVE ERRORS
!*               4 - 1D-VAR 7-LAYER CLEAR AIR ERRORS
!*               5 - 1D-VAR 7-LAYER CLOUDY ERRORS
!*               6 - 1D-VAR 7-LAYER MICROWAVE ERRORS

DATA &
 & (ZERRDZ(I,1),I=JPSLAY,1,-1)&
 & /27.00_JPRB,17.00_JPRB,25.00_JPRB,53.00_JPRB,33.00_JPRB,36.00_JPRB,74.00_JPRB/&
 & ,(ZERRDZ(I,2),I=JPSLAY,1,-1)&
 & /33.00_JPRB,20.00_JPRB,31.00_JPRB,56.00_JPRB,33.00_JPRB,36.00_JPRB,74.00_JPRB/&
 & ,(ZERRDZ(I,3),I=JPSLAY,1,-1)&
 & /33.00_JPRB,20.00_JPRB,31.00_JPRB,56.00_JPRB,33.00_JPRB,36.00_JPRB,74.00_JPRB/&
 & ,(ZERRDZ(I,4),I=JPSLAY,1,-1)&
 & / 8.81_JPRB, 7.70_JPRB,13.23_JPRB,19.62_JPRB,33.00_JPRB,36.00_JPRB,74.00_JPRB/&
 & ,(ZERRDZ(I,5),I=JPSLAY,1,-1)&
 & / 9.53_JPRB, 8.39_JPRB,13.61_JPRB,20.22_JPRB,33.00_JPRB,36.00_JPRB,74.00_JPRB/&
 & ,(ZERRDZ(I,6),I=JPSLAY,1,-1)&
 & /12.77_JPRB,11.70_JPRB,18.31_JPRB,22.86_JPRB,33.00_JPRB,36.00_JPRB,74.00_JPRB/  

!*          3.3.1 COPY DZ OBSERVATION ERRORS TO yomtvrad.h
!*                Convert to geopotential units.

IF(NDZLAY == JPSLAY .OR. LSCREEN) THEN
  DO JRET = 1,2*JPSRET
    DO JLAY = 1,JPSLAY
      OERRDZ(JLAY,JRET)=ZERRDZ(JLAY,JRET)*RG
    ENDDO
  ENDDO
ENDIF

!*          3.3.2 PWC OBSERVATION ERRORS IN yomtvrad.h
!                 OERRPWCREL=15% times Saturation PWC (see PWCOERR)
!                 ORERPWC= round off error

OERRPWCREL=0.15_JPRB
ORERPWC=0.5_JPRB
!*    ------------------------------------------------------------------
!*       4. SET UP LOGISTIC PARAMETRES FOR SATEM PWC COST FUNCTIONS
!           ------------------------------------------------------
!*          4.1. WHAT LAYERS TO USE.
DO JGRP = 1,NSATGRP
  IF(LSCREEN .OR. LECMWF) THEN
    MNPWCL(JGRP) = 3
    MPWCLNH(1:3,JGRP) =(/ 30000, 50000, 70000 /)
    MPWCLNL(1:3,JGRP) =(/ 50000, 70000,100000 /)
  ELSE
    MNPWCL(JGRP) = 0
  ENDIF
ENDDO

WRITE(IU,*) ' NO. OF SATEM PWC LAYERS TO BE USED: '
DO JGRP = 1,MIN(NSATGRP,IPRT)
  WRITE(IU,'(1x,2(A,I3),A,7(I4,A,I4,A))')&
   & ' NO: ',MNPWCL(JGRP),' SatGroup: ',JGRP &
   & ,' LAYER: ',(MPWCLNH(JLAY,JGRP)/100,'/'&
   & ,MPWCLNL(JLAY,JGRP)/100,','&
   & ,JLAY=1,MNPWCL(JGRP))  

  IF(MNPWCL(JGRP) > JPSLAY) THEN
    CALL ABOR1('SURAD:TOO MANY PWC LAYERS!')
  ENDIF
ENDDO
!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

900 CONTINUE
IF (LHOOK) CALL DR_HOOK('SURAD',1,ZHOOK_HANDLE)
END SUBROUTINE SURAD
