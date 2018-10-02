SUBROUTINE SULIMB(YDJOT)

!**** *SULIMB  - Set up all the logistic for limb observations.
!****              

!     Purpose.
!     -------
!           Prepare the logistic parameters needed:
!     (1) For the radiative transfer model used in the computation of
!     limb radiances, and its adjoint;
!     (2) For the diagnostic cost function table.

!**   Interface.
!**   ---------
!**   *CALL* * SULIMB *
!**         The common YOMLIMB is an implicit output of SULIMB as
!**         it contains all the logical parameters, which are needed
!**         in the observation operators for clear limb radiances.

!     Author: Niels Bormann
!     Date  : 05/11/2004

!     Externals.
!     ----------
!              RTL_SETUP  - SET-UP ROUTINE OF THE RTLIMB-CODE

!     Modifications
!     -------------
!        Y.Tremolet    29-May-2008 Print Jo table by bins
!        A.Geer        29-Nov-2010 Event and status summary in JO diag table
!        K. Yessad (July 2014): Move some variables.
!        C. Lupu (Nov 2014) Updates to sensors and platform lists from rttov_consts
!        D. Raspaud (July 2018) : Add GPSRO satellites
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE PARDIMO  , ONLY : JPXVAR
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMLIMB  , ONLY : Y_LIMBGRP_TABLE, NLIMBGRP,  &
  &  IRTLIMB_LIST, NRTLIMB_LIST, MSENSOR_MIPAS, MSENSOR_MLS, &
  &  MMETOP_1,MMETOP_2,MMETOP_3,MCHAMP,MTERRASARX,MGRACE_A,MGRACE_B, &
  &  MCOSMIC_1,MCOSMIC_2,MCOSMIC_3,MCOSMIC_4,MCOSMIC_5,MCOSMIC_6, &
  &  MTANDEMX,MPAZ,MOCEANSAT_2,MCNOFS,MCOMS_1,MCOMS_2,MSACC, &
  &  MFY_3C,MFY_3D, &
  &  MCOSMIC2_E1,MCOSMIC2_E2,MCOSMIC2_E3,MCOSMIC2_E4,MCOSMIC2_E5,MCOSMIC2_E6
USE YOMANCS  , ONLY : NMDI
USE YOMCOCTP , ONLY : NLIMB, CCMOOTP, NGPSRO, NLRAD
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMNMEV  , ONLY : NODEV1
USE YOMDB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(JO_TABLE), INTENT(INOUT)  :: YDJOT

LOGICAL :: LLP, LLABORT

INTEGER(KIND=JPIM) :: IRET,INFO(1),ICDTYP,ICDTYP_LAST
INTEGER(KIND=JPIM) :: ILEN
INTEGER(KIND=JPIM) :: J, IK
INTEGER(KIND=JPIM) :: ISATID, ISENSOR  ! Counter variables
INTEGER(KIND=JPIM) :: IU
INTEGER(KIND=JPIM) :: JISERIES, JISATID

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abortdb.intfb.h"
#include "rtl_setup.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SULIMB',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT

!     ------------------------------------------------------------------

!*       1. SET UP LOGISTIC PARAMETERS FOR LIMB COMPUTATIONS
!           ------------------------------------------------

IRET = 0
NLIMBGRP=0
YDJOT%JOT(NLIMB)%SIZE=0

!     1.1   ODB is asked to deliver a unique list of
!           satid, codetype and sensor, for obstype=limb.

CALL GSTATS(1797,0)
CALL GETDB('GETLIMBID', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  
CALL GSTATS(1797,1)

!     1.2   The ROBSU-array may contain duplicates; one per PE
!           The duplicates are removed in this loop.

ILEN=0
IF(IRET > 0) THEN
  ILEN=1
  ICDTYP_LAST=ROBSU(ILEN,MDB_CODETYPE_AT_HDR)
ENDIF
DO J=2,IRET
  ICDTYP=ROBSU(J,MDB_CODETYPE_AT_HDR)
  IF(ROBSU(J,MDB_SATID_AT_SAT) /= ROBSU(ILEN,MDB_SATID_AT_SAT) .OR. &
     & ICDTYP                  /= ICDTYP_LAST .OR. &
     & ROBSU(J,MDBSSIA)        /= ROBSU(ILEN,MDBSSIA) ) THEN  
    ILEN=ILEN+1
    ROBSU(ILEN,MDB_SATID_AT_SAT)    = ROBSU(J,MDB_SATID_AT_SAT)
    ROBSU(ILEN,MDB_CODETYPE_AT_HDR) = ROBSU(J,MDB_CODETYPE_AT_HDR)
    ROBSU(ILEN,MDBSSIA)             = ROBSU(J,MDBSSIA)
    ICDTYP_LAST                     = ROBSU(ILEN,MDB_CODETYPE_AT_HDR)
  ENDIF
ENDDO
NLIMBGRP=ILEN

WRITE(IU,*)'SULIMB: NLIMBGRP=',NLIMBGRP
IF (NLIMBGRP > 99) THEN
  WRITE(NULERR,*)'***PROGRAMMING ERROR IN SULIMB: NLIMBGRP > 99'
  CALL ABORTDB('SULIMB','NLIMBGRP > 99',NLIMBGRP)
ENDIF

!     1.3   Fill in general values for Y_LIMBGRP_TABLE

IF( NLIMBGRP > 0 ) ALLOCATE(Y_LIMBGRP_TABLE(NLIMBGRP))

LLABORT = .FALSE.
DO J=1,NLIMBGRP
  ISATID  = ROBSU(J,MDB_SATID_AT_SAT)
  ICDTYP  = ROBSU(J,MDB_CODETYPE_AT_HDR)
  ISENSOR = ROBSU(J,MDBSSIA)

  Y_LIMBGRP_TABLE(J)%BUFRSATID = ISATID
  Y_LIMBGRP_TABLE(J)%CODETYPE  = ICDTYP
  Y_LIMBGRP_TABLE(J)%SENSOR    = ISENSOR
  Y_LIMBGRP_TABLE(J)%SATGROUP  = J

  Y_LIMBGRP_TABLE(J)%RTID         = NMDI
  Y_LIMBGRP_TABLE(J)%RTSERIES     = NMDI
  Y_LIMBGRP_TABLE(J)%NMXCHAN      = 0
  Y_LIMBGRP_TABLE(J)%NLSAT        = 0

  IF(ICDTYP /= NLRAD) THEN
    Y_LIMBGRP_TABLE(J)%RTCOEF_POS = NMDI            ! No RT required
  ELSE
    Y_LIMBGRP_TABLE(J)%RTCOEF_POS = J

    IF ( ISENSOR /= MSENSOR_MIPAS ) THEN
      WRITE(IU,*)'***ERROR IN SULIMB: ISENSOR=',ISENSOR,&
       & ' OUT OF RANGE IN Y_LIMBGRP_TABLE(J): J,bufrsatid,codetype=',&
       & J,ISATID,ICDTYP
      LLABORT = .TRUE.
      CYCLE
    ENDIF
  ENDIF

ENDDO

IF (LLABORT) CALL ABORTDB('SULIMB', 'ISENSOR(S) OUT OF RANGE', -1)

!     1.4   Fill JO-Table structure JOT

YDJOT%JOT(NLIMB)%SIZE = NLIMBGRP
YDJOT%JOT(NLIMB)%NAME = CCMOOTP(NLIMB)
IF( NLIMBGRP > 0 ) ALLOCATE(YDJOT%JOT(NLIMB)%JOST(NLIMBGRP))
YDJOT%NJOTTSZ = YDJOT%NJOTTSZ + NLIMBGRP*YDJOT%NJOTISZ

DO J=1,NLIMBGRP
  ALLOCATE(YDJOT%JOT(NLIMB)%JOST(J)%COST (JPXVAR,YDJOT%NPRTBINS))
  ALLOCATE(YDJOT%JOT(NLIMB)%JOST(J)%COUNT(JPXVAR,YDJOT%NPRTBINS))
  ALLOCATE(YDJOT%JOT(NLIMB)%JOST(J)%COUNTALL(JPXVAR,YDJOT%NPRTBINS))
  ALLOCATE(YDJOT%JOT(NLIMB)%JOST(J)%EVENT1(JPXVAR,NODEV1))
  ALLOCATE(YDJOT%JOT(NLIMB)%JOST(J)%OBIMPACT(JPXVAR,YDJOT%NPRTBINS))

  ICDTYP = Y_LIMBGRP_TABLE(J)%CODETYPE
  ISATID = Y_LIMBGRP_TABLE(J)%BUFRSATID
  YDJOT%JOT(NLIMB)%JOST(J)%CODETYPE    = ICDTYP
  YDJOT%JOT(NLIMB)%JOST(J)%COST(:,:)   = 0.0_JPRB
  YDJOT%JOT(NLIMB)%JOST(J)%OBSERR(:)   = 0.0_JPRB
  YDJOT%JOT(NLIMB)%JOST(J)%BGERR(:)    = 0.0_JPRB
  YDJOT%JOT(NLIMB)%JOST(J)%OBIMPACT(:,:) = 0.0_JPRB
  YDJOT%JOT(NLIMB)%JOST(J)%COUNT(:,:)    = 0
  YDJOT%JOT(NLIMB)%JOST(J)%COUNTALL(:,:) = 0
  YDJOT%JOT(NLIMB)%JOST(J)%STATUS(:,:)   = 0
  YDJOT%JOT(NLIMB)%JOST(J)%EVENT1(:,:)   = 0
  YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:32) = '                                '
  WRITE(YDJOT%JOT(NLIMB)%JOST(J)%SNAME(12:16),'(I5)') Y_LIMBGRP_TABLE(J)%BUFRSATID  

ENDDO

!     1.5 Fill in the Y_LIMBGRP_TABLE 
!         Once there are more RTLIMB sounders available the following 
!         should be replaced with a call to a subroutine linking bufrsatid
!         with series and rtid used in RTLIMB (ie an updated version
!         of GETSATID)

IRTLIMB_LIST(1,1:3) = (/ 60,11, 1 /)          ! Envisat-1
IRTLIMB_LIST(2,1:3) = (/785, 9, 3 /)          ! EOS-Aura

DO J=1,NLIMBGRP
 
  IF( Y_LIMBGRP_TABLE(J)%CODETYPE == NLRAD ) THEN
    DO IK=1, NRTLIMB_LIST

      IF(  Y_LIMBGRP_TABLE(J)%BUFRSATID == IRTLIMB_LIST(IK,1) ) THEN 

        JISERIES = IRTLIMB_LIST(IK,2)
        JISATID  = IRTLIMB_LIST(IK,3)
        Y_LIMBGRP_TABLE(J)%RTSERIES  = JISERIES
        Y_LIMBGRP_TABLE(J)%RTID      = JISATID

        ISENSOR=Y_LIMBGRP_TABLE(J)%SENSOR

        SELECT CASE (JISERIES)
         CASE (11)
           YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8) = 'ENVISAT '
         CASE (9)
           YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8) = 'EOS     '
        END SELECT

        WRITE(YDJOT%JOT(NLIMB)%JOST(J)%SNAME(9:10),'(I2)') &
           &  Y_LIMBGRP_TABLE(J)%RTID  
        YDJOT%JOT(NLIMB)%JOST(J)%SNAME(18:24) = 'SENSOR='

        SELECT CASE (ISENSOR)
         CASE (MSENSOR_MIPAS)
           YDJOT%JOT(NLIMB)%JOST(J)%SNAME(25:29) = 'MIPAS'
         CASE (MSENSOR_MLS)
           YDJOT%JOT(NLIMB)%JOST(J)%SNAME(25:27) = 'MLS'
        END SELECT

      ENDIF
    ENDDO
  ELSEIF ( Y_LIMBGRP_TABLE(J)%CODETYPE == NGPSRO ) THEN
!!!    YDJOT%JOT(NLIMB)%jost(J)%sname(1:5)  = 'GPSRO'


! setting the GPSRO names in the JOT tables


    SELECT CASE (Y_LIMBGRP_TABLE(J)%BUFRSATID)  
    CASE (MMETOP_1)
    
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8) = 'METOP-1 '
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(18:24) = 'SENSOR='              
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(25:28) = 'GRAS'   
       
    CASE (MMETOP_2)
    
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8) = 'METOP-2 '
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(18:24) = 'SENSOR='              
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(25:28) = 'GRAS'   
       
    CASE (MMETOP_3)
    
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8) = 'METOP-3 '
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(18:24) = 'SENSOR='              
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(25:28) = 'GRAS'   

    CASE (MCHAMP)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:5)  = 'CHAMP'           

    CASE (MTERRASARX)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10) = 'TERRASAR-X'
      
    CASE (MTANDEMX)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'TANDEM-X'

    CASE (MPAZ)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:3)  = 'PAZ'

    CASE (MOCEANSAT_2)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10) = 'OCEANSAT-2'

    CASE (MFY_3C)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:5) = 'FY-3C'

    CASE (MFY_3D)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:5) = 'FY-3D'

    CASE (MGRACE_A)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:7)  = 'GRACE-A'           

    CASE (MGRACE_B)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:7)  = 'GRACE-B'           

    CASE (MCOSMIC_1)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'COSMIC-1'           

    CASE (MCOSMIC_2)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'COSMIC-2'           

    CASE (MCOSMIC_3)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'COSMIC-3'           

    CASE (MCOSMIC_4)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'COSMIC-4'           

    CASE (MCOSMIC_5)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'COSMIC-5'           

    CASE (MCOSMIC_6)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:8)  = 'COSMIC-6'

    CASE (MCOSMIC2_E1)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10)  = 'COSMIC2-E1'           

    CASE (MCOSMIC2_E2)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10)  = 'COSMIC2-E2'           

    CASE (MCOSMIC2_E3)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10)  = 'COSMIC2-E3'           

    CASE (MCOSMIC2_E4)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10)  = 'COSMIC2-E4'           

    CASE (MCOSMIC2_E5)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10)  = 'COSMIC2-E5'           

    CASE (MCOSMIC2_E6)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:10)  = 'COSMIC2-E6'
      
    CASE (MCNOFS)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:6)  = 'C/NOFS'
      
    CASE (MCOMS_1)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:6)  = 'COMS-1'
                 
    CASE (MCOMS_2)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:6)  = 'COMS-2'
      
    CASE (MSACC)
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:5)  = 'SAC-C'

    CASE DEFAULT 
      YDJOT%JOT(NLIMB)%JOST(J)%SNAME(1:5)  = 'GPSRO'
    
    END SELECT    

  ENDIF

ENDDO
      
IF( NLIMBGRP > 0 ) THEN
  IF(ANY(Y_LIMBGRP_TABLE(:)%RTSERIES /= NMDI)) CALL RTL_SETUP
ENDIF

CALL GSTATS(1797,0)
CALL PUTDB('GETLIMBID', 0, IRET, INFO, 0)
CALL GSTATS(1797,1)

!     1.6 PRINT the Y_LIMBGRP_TABLE

DO J=1,NLIMBGRP
  WRITE(IU,'(1x,2A,9(/A,I7))')&
   & ' JOT-sname: ',YDJOT%JOT(NLIMB)%jost(J)%sname,&
   & ' Y_LIMBGRP_TABLE%satgroup: ',  Y_LIMBGRP_TABLE(J)%satgroup,&
   & '                %codetype: ',  Y_LIMBGRP_TABLE(J)%codetype,&
   & '                %bufrsatid: ', Y_LIMBGRP_TABLE(J)%bufrsatid,&
   & '                %sensor: ',    Y_LIMBGRP_TABLE(J)%sensor,&
   & '                %rtseries: ',  Y_LIMBGRP_TABLE(J)%rtseries,&
   & '                %rtid: ',      Y_LIMBGRP_TABLE(J)%rtid,&
   & '                %rtcoef_pos: ',Y_LIMBGRP_TABLE(J)%rtcoef_pos,&
   & '                %nmxchan: ',   Y_LIMBGRP_TABLE(J)%nmxchan,&
   & '                %nlsat: ',     Y_LIMBGRP_TABLE(J)%nlsat
ENDDO

!     1.7 If bias correction needs to be specified, include it here

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SULIMB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SULIMB
