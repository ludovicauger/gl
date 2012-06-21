SUBROUTINE SUJB

!**** *SUJB*   - Routine to initialize Jb management common - YOMJG
!*               Background/First Guess constraint

!     Purpose.
!     --------
!           Initialize YOMJG
!**   Interface.
!     ----------
!        *CALL* *SUJB*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMJB

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley   *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-06-06
!        Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                            Use of MIOLIB for IO on forecast error files
!        Bill Heckley 04:02:92 - Provision for use of either P or T as mass
!                                variable
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        D. Giard :     93-06-25 Test on NEINI, for it is too late to modify it
!        E Andersson    06:07:93 : Non-separable structure functions
!        Roberto Buizza 93-10-27 : Covariance matrix constraint when
!                                  computing optimal perturbations
!        F. Bouttier    95-02-06 : Rename routine from SUJG0 to SUJB
!                                  Add more adjustable paramters
!        L. Isaksen     96-05-05 : Adapted for Message Passing
!        E. Holm        97-11-18 : Add ozone in Jb
!        F. Rabier      98-01-06 : set switches to false when LGUESS=false
!        G. Gregoric and S. Issara 97-05   3DVAR ALADIN
!        Y.Tremolet     05-01-01 : Remove NEINI
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Tremolet    10-Jun-2004 Initial condition optional in control variable
!        C. Fischer    21-May-2005 Aladin mean (U,V) components std dev (2 profiles)
!                      come in sujb just as spa1 now is in yomsp (so arp/ifs do see it)
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LOBSC1   ,LBACKG   ,LELAM
USE YOMVAR   , ONLY : LINITCV
USE YOMCT0B  , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMJG    , ONLY : &
 & L3DBGERR ,LCFCE    ,&
 & LSUBBG   ,&
 & LRDQERR  ,&
 & LJB_SPINDOWN  ,&
 & LJBTEST  ,LSPFCE   ,LJBENER  ,LFACHRO  ,&
 & LCLMSFCE ,LCORCOSU ,&
 & LJB_OMEGA_BALANCE  ,LJB_NONLINEAR_BALANCE ,&
 & LJB_NONLINEAR_CVHUM, LJB_NONLINEAR_CVO3, &
 & LJBBALBETA ,NPSMAX   ,&
 & NGEOBAL  ,NGEOCOR  ,NJBVERB  ,&
 & REDNMC   ,TMEANUVER,&
 & RAMENER  ,&
 & RSCENER  ,NOFCEF   ,&
 & LJGNRSGP ,L_JBVCOORD  
USE YOMCOSJB, ONLY: LJBZERO, LJPZERO, LJLZERO, LJTZERO
USE YOMNMIA  , ONLY : NLEX     ,NITNMI   ,NVMODF   ,NVMODF1  ,&
 & NVMODF2  ,NVMODM   ,NVMOD    ,NVMODJB  ,LNMIRQ   ,&
 & LRPIMP   ,LCONMO   ,LCOIMP  
USE YOMWAVELET,ONLY : LJBWAVELET, LJBWSTATS, LJBWFDMEM, CINBGSTATES, &
 & N_BGMEMBERS, N_BGDATES, NSMIN_WAVELET, L_IN_WAVELET_STATS_CALC, SKYLINE_TOL
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IITNMI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "namjg.h"
!      -----------------------------------------------------------

!*       1.    Set default values.
!              -------------------

!        1.1 Set implicit default values

IF (LHOOK) CALL DR_HOOK('SUJB',0,ZHOOK_HANDLE)
NGEOBAL = 1
NGEOCOR = 1
NJBVERB = 1
REDNMC  =  0.7_JPRB
RAMENER = -1.0_JPRB
RSCENER = 0.1_JPRB
LCFCE   = .FALSE.
LSPFCE  = .FALSE.
LSUBBG  = .TRUE.
L_JBVCOORD = .FALSE.
LJB_OMEGA_BALANCE = .FALSE.
LJB_NONLINEAR_BALANCE = .FALSE.
LJB_NONLINEAR_CVHUM = .FALSE.
LJB_NONLINEAR_CVO3 = .FALSE.
LJB_SPINDOWN = .FALSE.
LJBBALBETA = .FALSE.
NPSMAX = 15
LJGNRSGP= .FALSE.
LFACHRO = .TRUE.
LRDQERR = .FALSE.
LJBTEST = .FALSE.
LJBENER = .FALSE.
LJBWAVELET = .FALSE.
L_IN_WAVELET_STATS_CALC=.FALSE.
LJBWSTATS  = .FALSE.
LJBWFDMEM  = .FALSE.
CINBGSTATES = 'state_'
N_BGMEMBERS  = 0
N_BGDATES    = 0
NSMIN_WAVELET = MIN(15_JPIM, NSMAX)
SKYLINE_TOL=0.05_JPRB
LJBZERO=.false.
LJPZERO=.false.
LJLZERO=.false.
LJTZERO=.false.

IF(ALLOCATED(TMEANUVER)) DEALLOCATE(TMEANUVER)
IF (.NOT.LELAM) THEN
  ALLOCATE(TMEANUVER(1,1))
  TMEANUVER=0.0_JPRB
ELSE
  ALLOCATE(TMEANUVER(NFLEVG,2))
!cf will be set intelligently later on, in suejbstd
  TMEANUVER=0.0_JPRB
ENDIF

!        1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
  IF(NCONF /= 1.OR.LOBSC1) THEN
    NVMODF=MIN(7,NFLEVG)
    NVMODF1=NFLEVG
    NVMODF2=NFLEVG
  ENDIF
  IF(LGUESS.OR.(NCONF==801.AND.LBACKG)) THEN
    L3DBGERR= .TRUE.
    LCLMSFCE= .TRUE.
    LCORCOSU= .TRUE.
  ELSE
    L3DBGERR= .FALSE.
    LCLMSFCE= .FALSE.
    LCORCOSU= .FALSE.
  ENDIF
  IF (NCONF == 131) LJBWAVELET = .TRUE.
  LJB_OMEGA_BALANCE = .TRUE.
  LJB_NONLINEAR_BALANCE = .TRUE.
  LJB_NONLINEAR_CVHUM = .TRUE.
  LJB_NONLINEAR_CVO3 = .FALSE.
  LJB_SPINDOWN = .TRUE.
ELSE
  L3DBGERR= .FALSE.
  LCLMSFCE= .FALSE.
  LCORCOSU= .FALSE.
ENDIF

!      -----------------------------------------------------------

!*       2.    Read NAMELIST
!              -------------

CALL POSNAM(NULNAM,'NAMJG')
READ(NULNAM,NAMJG)

!      -----------------------------------------------------------

!*       3.    Processing of namelist parameters
!              ---------------------------------

!           3.1 Modify default settings for treatment of forecast errors
!               --------------------------------------------------------

IF (NCNTVAR == 1) LCFCE = .TRUE.
IF (NCONF==801.AND.LBACKG) THEN
  LSPFCE=.TRUE.
  LCFCE=.FALSE.
ENDIF
L3DBGERR = L3DBGERR .AND. .NOT.LCFCE

!*       3.2   Modify NMI settings if necessary
!              --------------------------------

WRITE(NULOUT,'('' *** Warning NMI settings possibly '',&
 & ''changed by SUJB ***'')')  
!     NITNMI MUST BE SET TO CORRECT VALUE TO ALLOW
!     APPROPRIATE SPACE FOR TRAJECTORY (*SUALLT*)
IITNMI = NITNMI
IF (NCONF/100 == 1) THEN
  IF (.NOT.LNMIRQ) NITNMI = 0
  WRITE(NULOUT,'('' NITNMI='',I3)') NITNMI
ENDIF
IF (NCONF/100 == 1.AND. LGUESS) THEN
  IF (LRPIMP) LCOIMP = .TRUE.
  IF (.NOT.LRPIMP .OR. (LRPIMP .AND.NLEX /= 0)) LCONMO=.TRUE.
  WRITE(NULOUT,'(''LCOIMP='',L1)') LCOIMP
  IF (NVMODF  > NFLEVG  ) NVMODF  = NFLEVG
  IF (NVMODF1 > NFLEVG  ) NVMODF1 = NFLEVG
  IF (NVMODF2 > NFLEVG+1) NVMODF2 = NFLEVG + 1
  IF (NVMODF  <= 0) NVMODF  = MIN(7,NFLEVG)
  IF (NVMODF1 <= 0) NVMODF1 = MIN(5,NFLEVG)
  IF (NVMODF2 <= 0) NVMODF2 = MIN(8,NFLEVG+1)
  IF (NVMODF2 <= NVMODF1) NVMODF2 = NVMODF1 + 1
  NVMODM = MAX(NVMOD,NVMODF)
  WRITE(NULOUT,'('' LCONMO='',L1,'', NVMODM='',I3)')LCONMO,NVMODM
  WRITE(NULOUT,'('' NVMODF ='',I3,'' NVMODF1='',I3,'' NVMODF2='',&
   & I3)') NVMODF,NVMODF1,NVMODF2  
ENDIF
NVMODJB=NVMODF2-1
WRITE(NULOUT,FMT='('' NVMODJB ='',I3)') NVMODJB

!        3.3 Size of Background Error Buffer

IF (YO3%LSPJB) THEN
  NOFCEF = 5*NFLEVG+1
ELSE
  NOFCEF = 4*NFLEVG+1
ENDIF

!        3.4 Namelist checking

IF (LJBWAVELET .AND. .NOT.LINITCV) THEN
  CALL ABOR1 ('Wavelet Jb requires active initial condition')  
ENDIF
IF (LJBWAVELET .AND. LJBWSTATS .AND. (N_BGMEMBERS<2 .OR. N_BGDATES<1)) THEN
  CALL ABOR1 ('Wavelet Jb: LJBWSTATS .AND. (N_BGMEMBERS<2 .OR. N_BGDATES<1)')  
ENDIF

!     ------------------------------------------------------------------

!*       4.    Print final values.
!              -------------------

WRITE(UNIT=NULOUT,FMT='(/,'' NAMELIST NAMJG  '')')
WRITE(NULOUT,NAMJG)

IF (LJBWAVELET) THEN
  WRITE (NULOUT,'(/'' Jb formulation is: Wavelet Jb'')')
  WRITE (NULOUT,'('' -----------------------------''/)')
ELSE
  WRITE(NULOUT,*)&
   & ' Jb is using a statistical balance formulation (J. Derber)'  
ENDIF

IF (LJBWAVELET .AND. LJBWSTATS) &
 & WRITE(NULOUT,'('' Wavelet Jb statistics file will be recalculated'')')  

IF (L_JBVCOORD) &
 & WRITE(NULOUT,'('' Jb vertical coordinate will be used'')')  

IF (LCFCE) &
 & WRITE(NULOUT,'('' Background errors will be horizontally averaged'')')  

IF (LSPFCE) &
 & WRITE(NULOUT,'('' Background error normalization in spectral space'')')  

IF (.NOT. LJBENER) &
 & WRITE(NULOUT,'('' Non-Separable Structure Functions will be used'')')  

IF (LJB_OMEGA_BALANCE) &
 & WRITE(NULOUT,'('' The balance operator includes an omega equation'')')  

IF (LJB_NONLINEAR_BALANCE) &
 & WRITE(NULOUT,'('' Mass-wind balance is linearized nonlinear balance'')')  

IF (LJB_NONLINEAR_CVHUM) &
 & WRITE(NULOUT,'('' Nonlinear normalized relative humidity control variable'')')  

IF (LJB_NONLINEAR_CVO3) &
 & WRITE(NULOUT,'('' Nonlinear normalized  control variable'')')  

IF (LJB_SPINDOWN) &
 & WRITE(NULOUT,'('' Limiting q increments to reduce spindown'')')  

IF (LJBBALBETA) &
 & WRITE(NULOUT,'('' Mass-wind balance is beta-plane linear balance'')')  

WRITE (NULOUT,'(/)')

WRITE(NULOUT,*)'SUJB: LJBWAVELET=',LJBWAVELET
WRITE(NULOUT,*)'SUJB: LJBWSTATS=',LJBWSTATS
WRITE(NULOUT,*)'SUJB: L_JBVCOORD=',L_JBVCOORD
WRITE(NULOUT,*)'SUJB: LCFCE=',LCFCE
WRITE(NULOUT,*)'SUJB: LSPFCE=',LSPFCE
WRITE(NULOUT,*)'SUJB: LJBENER=',LJBENER
WRITE(NULOUT,*)'SUJB: LJB_OMEGA_BALANCE=',LJB_OMEGA_BALANCE
WRITE(NULOUT,*)'SUJB: LJB_NONLINEAR_BALANCE=',LJB_NONLINEAR_BALANCE
WRITE(NULOUT,*)'SUJB: LJB_NONLINEAR_CVHUM=',LJB_NONLINEAR_CVHUM
WRITE(NULOUT,*)'SUJB: LJB_NONLINEAR_CVO3=',LJB_NONLINEAR_CVO3
WRITE(NULOUT,*)'SUJB: LJB_SPINDOWN=',LJB_SPINDOWN
WRITE(NULOUT,*)'SUJB: LJBZERO=',LJBZERO,'LJPZERO=',LJPZERO, &
                   & 'LJTZERO=',LJTZERO,'LJLZERO=',LJLZERO

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJB',1,ZHOOK_HANDLE)
END SUBROUTINE SUJB

