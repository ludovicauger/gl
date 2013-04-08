SUBROUTINE SUMCC(KULOUT)

!**** *SUMCC* * - ROUTINE TO INITIALIZE SWITCHES FOR THE CLIMATE VERSION

!     PURPOSE.
!     --------
!        SET DEFAULT VALUES, THEN READS NAMELIST NAMMCC

!**   INTERFACE.
!     ----------
!        *CALL* *SUMCC(...)*

!     EXPLICIT ARGUMENTS :  KULOUT
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMMCC

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!      Michel Deque *CNRM*
!      ORIGINAL : 92-09-15

!     MODIFICATIONS.
!     --------------
!      Modified by M.Hamrud     : 04-10-01 CY28 Cleaning
!      Modified by D. Giard     : 04-09-15 new 923 configurations allowed
!      Modified by A.Alias      : GMEGEC/EAC list of modifications
!      JPh. Piedelievre : coupled model in distributed memory mode.
!                                 coupled model in UPDCPL mode (LMCC05,NFRCPL)
!      JJMorcrette, 20060605 MODIS albedo
!      JJMorcrette, 20061026 DU, BC, OM, SU, VOL, SOA climatological fields
!      S. Boussetta/G.Balsamo      May 2009   (Add switch for variable LAI: LLELAIV)
!      A.Alias    ,20091014 new keys LCURR and LGELAT added
!                           MPI1 + ocean currents (J-F. Gueremy)
!                           Print of NOACOMM added (E.Maisonnave)
!      K. Yessad (Jan 2012): remove old 923
!      ----------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULNAM
USE YOMMCC   , ONLY : N923     ,&
 & NOACOMM  ,LMCC01   ,LMCC02   ,LMCC03   ,LMCC04   ,&
 & LMCCEC   ,LMCCIEC  ,LMCCICEIC,&
 & LMCC05   ,NFRCPL   ,LCURR    ,LGELATO, LMCC01_MSE, &
 & LNEMOCOUP, LNEMO1WAY, LNEMOFLUXNC, LMCCDYNSEAICE, LMULTIYR,&
 & LNEMOLIMGET, LNEMOLIMPUT,LNEMOLIMALB, LNEMOLIMTEMP,LNEMOLIMTHK
USE YOMCT0   , ONLY : NSTOP     ,NFRCO
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT
USE YOMDYN   , ONLY : TSTEP
USE YOMMP0   , ONLY : MYPROC

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
INTEGER(KIND=JPIM)               :: IOPROC, ISTEP, ITIM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "posnam.intfb.h"
#include "nammcc.nam.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMCC',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

!        1.1 Set implicit default values

LMCC01 = .FALSE.
LMCC02 = .FALSE.
LMCC03 = .FALSE.
LMCC04 = .FALSE.
LMCC05 = .FALSE.
LMCCEC = .FALSE.
LMCCIEC= .TRUE.
LMCCICEIC = .FALSE.
N923 = 0
NOACOMM=2
NFRCPL=999999
LCURR=.FALSE.
LGELATO=.FALSE.
LMCC01_MSE = .FALSE.
LNEMOCOUP=.FALSE.
LNEMO1WAY=.FALSE.
LNEMOFLUXNC=.FALSE.
LMCCDYNSEAICE= .FALSE.
LMULTIYR=.FALSE.

!      ----------------------------------------------------------------

!*       2.    MODIFIES DEFAULT VALUES.
!              ------------------------

CALL POSNAM(NULNAM,'NAMMCC')
READ(NULNAM,NAMMCC)

N923 = MAX(0,MIN(11,N923))
IF (NFRCPL <= 0) THEN
  NFRCPL=NSTOP+1
  WRITE(KULOUT,*) ' IN SUMCC, NFRCPL REPLACED BY : ',NFRCPL
ENDIF
IF (LMCCEC) THEN
  NFRCPL=NFRCO
  WRITE(KULOUT,*) ' IN SUMCC, NFRCPL UPDATED BY ECMWF ROUTINES: ',NFRCPL
ENDIF

IF (.NOT.LNEMOCOUP) THEN
   LNEMO1WAY=.FALSE.
   LNEMOFLUXNC=.FALSE.
ENDIF

IF (.NOT.LMCC04) THEN
   WRITE(NULOUT,*) 'Uncoupled run so resetting LMCCDYNSEAICE'
ENDIF

IF (.NOT.LMCCDYNSEAICE) THEN !Use of dynamic sea-ice model
   LNEMOLIMGET = .FALSE. 
   LNEMOLIMPUT = .FALSE.
   LNEMOLIMALB = .FALSE. 
   LNEMOLIMTEMP = .FALSE. 
   LNEMOLIMTHK = .FALSE.
   WRITE(NULOUT,*) 'LIM switches reset since LMCCDYNSEAICE is false'
ENDIF

!      -----------------------------------------------------------

!*       3.    PRINTS FINAL VALUES.
!              --------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMMCC '')')
WRITE(UNIT=KULOUT,FMT='(&
 & '' LCURR = '',L2,'' LGELATO = '',L2, &
 & '' LMCC01 = '',L2,'' LMCC02 = '',L2,'' LMCC03 = '',L2, &
 & '' LMCC04 = '',L2,'' LMCCEC = '',L2,'' LMCCIEC= '',L2/ &
 & '' LMCCICEIC= '',L2/ &
 & '' N923 ='',I2,'' LMCC05 = '',L2, &
 & '' NFRCPL = '',I6,'' NOACOMM ='',I1,'' LMCC01_MSE ='',L2)')&
 & LCURR,LGELATO, &
 & LMCC01,LMCC02,LMCC03,LMCC04,LMCCEC,LMCCIEC,LMCCICEIC, &
 & N923,LMCC05, NFRCPL , NOACOMM, LMCC01_MSE
WRITE(UNIT=KULOUT,FMT='('' COMMON YOMMCC NEMO PART'')')
WRITE(UNIT=KULOUT,FMT='(&
 & '' LNEMOCOUP = '',L2, &
 & '' LNEMO1WAY = '',L2,'' LNEMOFLUXNC = '',L2,'' LMCCDYNSEAICE = '',L2, &
 & '' LNEMOLIMGET = '',L2,'' LNEMOLIMPUT = '',L2, &
 & '' LNEMOLIMALB = '',L2,'' LNEMOLIMTEMP = '',L2,'' LNEMOLIMTHK = '',L2)')&
 & LNEMOCOUP, LNEMO1WAY, LNEMOFLUXNC, LMCCDYNSEAICE, &
 & LNEMOLIMGET, LNEMOLIMPUT,LNEMOLIMALB, LNEMOLIMTEMP,LNEMOLIMTHK
!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUMCC',1,ZHOOK_HANDLE)
END SUBROUTINE SUMCC
