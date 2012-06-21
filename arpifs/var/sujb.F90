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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LOBSC1   ,&
 & LBACKG  
USE YOMCT0B  , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMJG    , ONLY : &
 & L3DBGERR ,LCFCE    ,&
 & LSUBBG   ,&
 & LRDQERR  ,&
 & LJBTEST  ,LSPFCE   ,LJBENER  ,LFACHRO  ,&
 & LCLMSFCE ,LCORCOSU ,&
 & LJB_OMEGA_BALANCE  ,LJB_NONLINEAR_BALANCE ,&
 & LJB_NONLINEAR_CVHUM,LJBBALBETA ,NPSMAX   ,&
 & NGEOBAL  ,NGEOCOR  ,NJBVERB  ,&
 & REDNMC   ,&
 & RAMENER  ,&
 & RSCENER  ,NOFCEF   ,&
 & LJGNRSGP ,L_JBVCOORD  
USE YOMNMIA  , ONLY : NLEX     ,NITNMI   ,NVMODF   ,NVMODF1  ,&
 & NVMODF2  ,NVMODM   ,NVMOD    ,NVMODJB  ,LNMIRQ   ,&
 & LRPIMP   ,LCONMO   ,LCOIMP  
USE YOMWAVELET,ONLY : LJBWAVELET, LJBWSTATS, CINFCDF, CINREF,&
 & N_FCDIFFS, N_DIFFS_PER_REF, LJBWFDMEM, N_WAVELET_CUTOFFS,&
 & N_WAVELET_SCALES, NSMIN_WAVELET  
USE YOM_YGFL , ONLY : YO3

IMPLICIT NONE

INTEGER(KIND=JPIM), PARAMETER :: JPNSCALES=16
INTEGER(KIND=JPIM) :: ICUTOFFS(JPNSCALES)= &
 & (/319, 255, 213, 159, 95, 63, 42, 30, 21, 15, 10, 7, 5, 3, 2, 1/)  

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
LJBBALBETA = .FALSE.
NPSMAX	= 15
LJGNRSGP= .FALSE.
LFACHRO = .TRUE.
LRDQERR = .FALSE.
LJBTEST = .FALSE.
LJBENER = .FALSE.
LJBWAVELET = .FALSE.
LJBWSTATS  = .FALSE.
LJBWFDMEM  = .FALSE.
CINFCDF    = 'fcdiff'
CINREF     = 'rstate'
N_FCDIFFS  = 0
N_DIFFS_PER_REF = 0
NSMIN_WAVELET = MIN(30_JPIM, NSMAX)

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
  LJB_OMEGA_BALANCE = .TRUE.
  LJB_NONLINEAR_BALANCE = .TRUE.
  LJB_NONLINEAR_CVHUM = .TRUE.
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

IF (YO3%LSP) THEN
  NOFCEF = 5*NFLEVG+1
ELSE
  NOFCEF = 4*NFLEVG+1
ENDIF

!        3.4 Namelist checking

IF (LJBWAVELET) THEN
  IF (LJBWSTATS.AND.N_FCDIFFS <= 0)&
   & CALL ABOR1 ('Wavelet Jb: LJBWSTATS.AND.N_FCDIFFS <= 0')  

!       Do some dimensioning

  N_WAVELET_SCALES=JPNSCALES
  DO WHILE (ICUTOFFS(1+JPNSCALES-N_WAVELET_SCALES) > NSMAX)
    N_WAVELET_SCALES = N_WAVELET_SCALES - 1
  ENDDO

  ALLOCATE (N_WAVELET_CUTOFFS(1:N_WAVELET_SCALES+1))

  N_WAVELET_CUTOFFS(1:N_WAVELET_SCALES) =&
   & ICUTOFFS(1+JPNSCALES-N_WAVELET_SCALES:JPNSCALES)  

  N_WAVELET_CUTOFFS(N_WAVELET_SCALES+1) = 0

ENDIF

!     ------------------------------------------------------------------

!*       4.    Print final values.
!              -------------------

WRITE(UNIT=NULOUT,FMT='(/,'' NAMELIST NAMJG  '')')
WRITE(NULOUT,NAMJG)

IF (LJBWAVELET) THEN
  WRITE (NULOUT,'(/'' Jb formulation is: Wavelet Jb'')')
  WRITE (NULOUT,'('' -----------------------------''/)')
  WRITE (NULOUT,*) 'Number of wavelet scales: ',N_WAVELET_SCALES
  WRITE (NULOUT,*) 'Wavelet filter cutoffs: ',&
   & N_WAVELET_CUTOFFS(1:N_WAVELET_SCALES)  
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

IF (LJBBALBETA) &
 & WRITE(NULOUT,'('' Mass-wind balance is beta-plane linear balance'')')  

WRITE (NULOUT,'(/)')
!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJB',1,ZHOOK_HANDLE)
END SUBROUTINE SUJB

