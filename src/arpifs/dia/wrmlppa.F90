SUBROUTINE WRMLPPA(CDCONF)

!     Purpose.
!     --------
!     Write out the model level fields to ARPEGE file

!**   Interface.
!     ----------
!        *CALL* *WRMLPPA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original 96-02-05 (From WRMLPP)
!   Modified 98-04-06  R. El Khatib No packing for surface geopotential
!   Modified 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!   Modified 98-08-10 by K. YESSAD Removal of LRPOLE option.
!    - removal of argument .FALSE. in 'CALL SPEREE'.
!    - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!   Modified 98-09-07 D. Giard Save grid-point fields - finalisation
!   Modified 98-09-10 C. Fischer Change name of passive tracers
!   Modified 99-07-20 M. Hamrud  Remove options
!   Modified 99-07-06 A. Peuch Add ozone
!   Modified 99-07-19 D. Giard LINITER moved from YOMNMIA to YOMINI
!   Modified 99-07-29 R. El Khatib Fix CFNHWF vs NSTROUT
!   Modified 99-12-28 R. El Khatib Remove poles rows
!   Modified 00-07-11 D. Giard Spectral fields written during finalisation
!   Modified 00-08-01 A. Peuch Name of scalar variables
!   Modified 00-11-04 S. Ivatek-Sahdan Merge with EWRMLPPDM + cleaning
!   Modified 01-03-19 S. Ivatek-Sahdan call DIWRSPE -> call DIWRSPE0 
!   Modified 01-03-21 S. Ivatek-Sahdan Add call WRGRIDUA
!   Modified 01-03-22 S. Ivatek-Sahdan bf of mergeing
!   Modified 01-06-25 J. Masek - rescaling of new NH variables
!   R. El Khatib : 01-08-07 Pruning options + wrspeca
!   Modified 01-10-17 P. Marquet: INUMG instead of IFIELD in ZREALG
!   Modified 02-03-08 C. Fischer: rescaling of NH var. moved to wrspeca
!   Modified 02-09-30 P. Smolikova : interface to WRSPECA for d4 in NH
!   O.Spaniel    : 03-04-15 cleaning-added interface wrspeca.h
!   R. El Khatib : 03-04-17 Cleanups
!   K. YESSAD    : 03-07-04 Bugfix for lsprt=true.
!   R. El Khatib : 03-08-08 gfl+get rid of wrspeca dummies since it is called
!                  one here
!   R. El Khatib : 03-08-18 Roughness lengths not packed
!   G. Hello : 03-09-19 rescaling of NH var
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   Modified 02-07-17 P. Marquet add VCLIA for aerosol files
!   M.Hamrud      01-Jul-2006 Revised surface fields
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   Y.Seity        11-Jan-2008 Add CDCONF(1:1)='S' for surfex ouput files
!   R. El Khatib : 15-Sep-2008 I/O savings
!   A.Alias      : 07-Aug-2009 Add CDCONF(1:1)='Q' when surfex and hist. ouput files
!   R. El Khatib : 18-Mar-2010 WRGRIDA + barrier
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCFU   , ONLY : LCUMFU
USE YOMCT0   , ONLY : LELAM    ,LFBDAP   ,LOBSC1   ,LOUTPUT ,LSPRT    , &
 & LNHDYN   ,NCONF
USE YOMDYNA  , ONLY : LRWSDLR
USE YOMCT1   , ONLY : LRFILAF
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2   ,LNOEXTZ
USE YOMLUN   , ONLY : NULHWF   ,NULOUT
USE YOMMP    , ONLY : MYPROC   ,NSTROUT
USE YOMOP    , ONLY : CFNHWF
USE YOMPHY   , ONLY : LMPHYS
USE YOMPPC   , ONLY : LRSUP
USE YOMSP    , ONLY : SPSPD    ,SPSVD    ,SPNHX    ,SPT      ,SPSP 
USE YOMXFU   , ONLY : LXFU
USE YOM_YGFL , ONLY : YGFL

IMPLICIT NONE

CHARACTER(LEN=1),INTENT(IN) :: CDCONF

!     ------------------------------------------------------------------

CHARACTER(LEN=4):: CLINC

REAL(KIND=JPRB), ALLOCATABLE :: ZSPT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPSPD(:,:),ZSPSVD(:,:),ZSPSP(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPNHX(:,:)

INTEGER(KIND=JPIM) :: IUNTIN, IREP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "especrt.intfb.h"
#include "inifaout.intfb.h"
#include "specrt.intfb.h"
#include "spnh_conv_nhvar.intfb.h"
#include "spnh_conv_prhs.intfb.h"
#include "wrfu.intfb.h"
#include "wrgridua.intfb.h"
#include "wrspeca.intfb.h"
#include "wrgpa.intfb.h"
#include "wrxfu.intfb.h"
#include "wrgrida.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPPA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.   PREPARATIONS.
!             -------------

IF(LOUTPUT) WRITE(NULOUT,*) 'WRMLPPA NSTEP=',NSTEP

CALL INIFAOUT(CDCONF,CLINC,IUNTIN)

!     ------------------------------------------------------------

!        1.2    COMPUTE T FROM RT AND Q
!               -----------------------

! * "Tv" is saved in ZSPT;
!   one then computes "T" from "Tv" and "q" and fills SPT with "T".
SELECT CASE (LSPRT)
CASE (.TRUE.)
  ALLOCATE(ZSPT(NFLSUR,NSPEC2))
  ZSPT(1:NFLSUR,1:NSPEC2)=SPT(1:NFLSUR,1:NSPEC2)
  SELECT CASE (LELAM)
  CASE (.TRUE.)
    CALL ESPECRT(1)
  CASE DEFAULT
    CALL SPECRT(1)
  END SELECT
END SELECT

!       1.3     COMPUTE PD,VD
!               -------------
IF (LNHDYN) THEN
  IF (LRWSDLR) ALLOCATE(ZSPSP(NSPEC2))
  ALLOCATE(ZSPSPD(NFLSUR,NSPEC2))
  ALLOCATE(ZSPSVD(NFLSUR,NSPEC2))
  ALLOCATE(ZSPNHX(NFLSUR,NSPEC2))
    
!copy to avoid overwriting
  IF (LRWSDLR) ZSPSP(:)=SPSP(:)
  ZSPSPD(:,:)=SPSPD(:,:)
  ZSPSVD(:,:)=SPSVD(:,:)
  ZSPNHX(:,:)=SPNHX(:,:)
    
!scaling
  CALL SPNH_CONV_NHVAR(.TRUE.)
  IF (LRWSDLR) CALL SPNH_CONV_PRHS(.TRUE.)
ENDIF

!     ------------------------------------------------------------
!*       2.     SEND SPECTRAL DATA ON MODEL LEVELS.
!               -----------------------------------

IF ((CDCONF == 'A').OR.(CDCONF == 'F').OR.(CDCONF == 'D').OR.&
   & (CDCONF == 'J').OR.(CDCONF == 'Q')) THEN  
  IF(LNOEXTZ) THEN
    CALL WRGPA(IUNTIN)
  ELSE
    CALL WRSPECA(IUNTIN)
  ENDIF
ENDIF

! * One now restores "Tv" in SPT.
SELECT CASE (LSPRT)
CASE (.TRUE.)
  SPT(1:NFLSUR,1:NSPEC2)=ZSPT(1:NFLSUR,1:NSPEC2)
  DEALLOCATE(ZSPT)
END SELECT
!restore NH-model variables
IF (LNHDYN) THEN
  IF (LRWSDLR) SPSP(:)=ZSPSP(:)
  SPSPD(:,:)=ZSPSPD(:,:)
  SPSVD(:,:)=ZSPSVD(:,:)
  SPNHX(:,:)=ZSPNHX(:,:)

  IF (LRWSDLR) DEALLOCATE(ZSPSP) 
  DEALLOCATE(ZSPSPD)
  DEALLOCATE(ZSPSVD)
  DEALLOCATE(ZSPNHX)
ENDIF

!     ------------------------------------------------------------
!*       3.    WRITE OUT GRID POINT FIELDS.
!              ---------------------------

IF( (LRSUP.AND.LMPHYS.AND.(CDCONF == 'A'.OR.&
   & CDCONF == 'F'.OR.CDCONF == 'P'.OR.CDCONF == 'X'.OR.CDCONF == 'Q').OR.&
   & LOBSC1.OR.NCONF == 131).OR.&
   & (LELAM.AND.NCONF /= 601) ) THEN  
  CALL WRGRIDA(IUNTIN)
ELSE
  WRITE(UNIT=NULOUT,FMT='(A)')'! SURFACE FIELDS NOT WRITTEN'
ENDIF
!      -----------------------------------------------------------
!*       4.    WRITE OUT UPPER AIR GRID POINT FIELDS.
!              --------------------------------------

IF (YGFL%NUMGPFLDS>0) THEN
  CALL WRGRIDUA(IUNTIN)
ENDIF

!     ------------------------------------------------------------------
!*       5.    WRITE INSTANTANEOUS DIAGNOSTICS.
!              --------------------------------

IF (LXFU.AND.LFBDAP.AND.&
   & (CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'X'.OR.CDCONF == 'Q')) THEN  
  CALL WRXFU(IUNTIN)
ENDIF

!     ------------------------------------------------------------------
!*       6.    WRITE CUMULATED DIAGNOSTICS.
!              ----------------------------

IF (LCUMFU.AND.LFBDAP.AND.&
   & (((CDCONF == 'A'.OR.CDCONF == 'F'.OR.CDCONF == 'Q').AND.(NSTEP > 0)).OR.&
   & (CDCONF == 'G'))) THEN  
  CALL WRFU(IUNTIN)
ENDIF

!     ------------------------------------------------------------------
!*       7.    CLOSE FILES.
!              ------------

IF (MYPROC <= NSTROUT) THEN
  IF (MYPROC == 1) THEN
    IF (LRFILAF) THEN
      CALL LFILAF(IREP,IUNTIN,.FALSE.)
    ENDIF
    CALL FAIRME(IREP,IUNTIN,'KEEP')
    IF ((NSTEP >= 0).AND.(CDCONF == 'A'.OR.CDCONF == 'F'.OR.&
       & CDCONF == 'P'.OR.CDCONF == 'X'.OR.CDCONF == 'Q')) THEN  
      OPEN (UNIT=NULHWF,FILE=CFNHWF,FORM='FORMATTED')
      REWIND(NULHWF)
      WRITE(NULHWF,'(A4)') CLINC
      CLOSE(UNIT=NULHWF,STATUS='KEEP')
    ENDIF
  ELSE
    CALL FAIRNO(IREP,IUNTIN,'DELETE')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPPA',1,ZHOOK_HANDLE)
END SUBROUTINE WRMLPPA
