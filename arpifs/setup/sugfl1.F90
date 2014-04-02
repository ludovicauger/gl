SUBROUTINE SUGFL1

!     ----------------------------------------------------------------------
!**** *SUGFL1 * - Setting up GFL environment: part 1

!     Purpose.
!     --------
!      Initialization of YOM_YGFL, part 1.
!      Reads NAMGFL.
!      Does checkings on Y[X]_NL attributes.
!      If NCHEM>0 NAMCHEM is read too.

!**   Interface.
!     ----------
!        *CALL* *SUGFL1*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15
!      Code in SUDIM1 until 2011
!      Creation of SUGFL1 in Nov 2011.

!     Modifications.
!     --------------
!      K. YESSAD (Nov 2011) former GFL SUDIM1 code put in new SUGFL1
!      A. Inness  23 Mar 2012 Changes for CHEM fields
!      M. Diamantakis Feb-2013: Changes to support mass fixers

!     ----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMCT0   , ONLY : LECMWF
USE YOMDYNA  , ONLY : LSLDIA
USE YOM_YGFL , ONLY : YQ_NL    ,YI_NL    ,YL_NL    ,YS_NL    ,YR_NL    , &
 & YLCONV_NL,YICONV_NL,YRCONV_NL,YSCONV_NL, &
 & YG_NL    ,YH_NL   ,YTKE_NL  ,YEFB1_NL  ,YEFB2_NL  ,YEFB3_NL, YA_NL  ,YO3_NL   , &
 & YEXT_NL  ,YCPF_NL  , &
 & YSPF_NL  , YSRC_NL,YCVGQ_NL ,YAERO_NL ,YGHG_NL  ,YGRG_NL  ,YTRAC_NL ,YCHEM_NL , &
 & YSDSAT_NL, YCVV_NL,YFORC_NL ,YQVA_NL  ,YEZDIAG_NL, YUOM_NL  ,YUAL_NL, &
 & YDOM_NL  , YDAL_NL,YUEN_NL  ,YUNEBH_NL,YERA40_NL ,NGFL_EXT  ,YNOGW_NL, NACTAERO,&
 & YIRAD_NL,  YLRAD_NL,  NPMFIX,  NOPTMFIX,  NOPTNEGFIX, NOPTVFE, NMFDIAGLEV, &
 & NAERO    , NGHG   ,NGRG     ,NTRAC    ,NGFL_FORC ,NGFL_EZDIAG,NERA40, &
 & YRKTH_NL ,YRKTQV_NL,YRKTQC_NL,YTTE_NL, YMXL_NL, YSCC2_NL, YGCCA_NL  , &
 & LAEROSFC ,LAERODIU,LFIRE    ,LCO2SFC, YGRGTEND_NL , LCH4SFC, YLRCH4_NL, &
 & YCH4S_NL, LTRCMFIX, LTRCMFIX_PS, LTRCMFBC, LTRCMFPR, LTRCMFMG, LEXTRADF, NGRG_ASSIM, NGRG_CPLO4 , &
 & NSLDIA, NSLDIAGP, YSLDIA_NL, YAEROUT_NL, YUVP_NL, NAEROUT, NUVP, LAEROUT, LUVPOUT, &
 & NCHEM , NCHEM_ASSIM, NCHEM_FLX, NCHEM_DV, NCHEM_TC, NCHEM_SCV, YPHYS_NL, NGFL_PHYS, JPCHEM_ASSIM
USE TYPE_GEMS_PROFILES, ONLY : NGEMS
USE CHEM_MIX , ONLY : CHEM_SCHEME, LCHEM_DIA, LCHEM_DDFLX, LCHEM_ACNOX, &
 & LCHEM_LIGHT, LCHEM_DIAC, LCHEM_ANAO3, LCHEM_JOUT, &
 & LCHEM_NOXADV, LCHEM_STMA, LTRCMFP, LTRCMFA_DIF, LTRCMFA_VER, LTRCMFA_LAP, &
 & LCHEM_0NOX
USE YOMGRIB, ONLY : NGRBGRG, NGRBGRGSFC, NGRBTCGRG, NGRBTRAC, NGRBTRACSFC, NGRBTCTRAC, NGRBCHEM

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namchem.nam.h"
#include "namgfl.nam.h"

!     ------------------------------------------------------------------

#include "posnam.intfb.h"
#include "suctrl_gflattr.intfb.h"
#include "sudefo_gflattr.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGFL1',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. SET DEFAULT VALUES.
!           -------------------

!        1.1  Set implicit default values for GFL dimensions

NERA40=0
IF ( LSLDIA ) THEN
  NSLDIA=7
  NSLDIAGP=1
ELSE
  NSLDIA=0
  NSLDIAGP=0
ENDIF
NGHG=0
NTRAC=0
NGRG=0
NGRG_CPLO4=0
NGRG_ASSIM=0
NAERO=0
NACTAERO=0
NAEROUT=0
NUVP=0
NGFL_FORC=0
NGFL_EZDIAG=0
NGFL_EXT=0
NCHEM=0
NCHEM_ASSIM=0
NCHEM_FLX=0
NCHEM_DV=0
NCHEM_SCV=0
NCHEM_TC=0
IF (LECMWF) THEN
  NGFL_PHYS=8
ELSE
  NGFL_PHYS=0
ENDIF

!        1.2  Set implicit default values for logical variables other than GFL attributes

LAEROUT=.FALSE.
LUVPOUT=.FALSE.
LAEROSFC=.FALSE.
LAERODIU=.FALSE.
LCO2SFC=.FALSE.
LFIRE=.FALSE.
LCH4SFC=.FALSE.
LTRCMFIX=.FALSE.
LTRCMFIX_PS=.FALSE.
LTRCMFBC=.FALSE.
LEXTRADF=.FALSE.
LTRCMFPR=.FALSE.
LTRCMFMG=.FALSE.
NOPTMFIX=1
NOPTNEGFIX=1
NOPTVFE=0
NPMFIX=1
NMFDIAGLEV=0

!        1.3  Set implicit default values for GFL attributes
!             All the GFL attributes defaults computed before reading the
!             namelist NAMGFL SHOULD be defined in SUDEFO_GFLATTR

CALL SUDEFO_GFLATTR

!     ------------------------------------------------------------------

!*       2. READ NAMELIST.
!           --------------

CALL POSNAM(NULNAM,'NAMGFL')
READ(NULNAM,NAMGFL)

!     ------------------------------------------------------------------

!*       3. CHECKINGS.
!           ----------

CALL SUCTRL_GFLATTR

!     ------------------------------------------------------------------

!*       5. FILL SOME GRIB CODES FOR GRG, TRAC.
!           -----------------------------------

!*       5.1  FILL NGRBGRG, NGRBGRGSFC and NGRBTCGRGF from Namelist input
!             one should get rid of NGRBGRG, NGRBGRGSFC and NGRBTCGRGF
!             in the future and always refer to YGRG 

NGRBGRG = -999
NGRBGRGSFC = -999
NGRBTCGRG = -999
NGRBCHEM = -999

IF(NGRG > 0 ) THEN
  DO JGFL = 1, NGRG
    NGRBGRG(JGFL) = YGRG_NL(JGFL)%IGRBCODE
    NGRBGRGSFC(JGFL) = YGRG_NL(JGFL)%IGRIBSFC
    NGRBTCGRG(JGFL) = YGRG_NL(JGFL)%IGRIBTC
    IF (YGRG_NL(JGFL)%NCOUPLO4 > 0 ) THEN 
      NGRG_CPLO4=NGRG_CPLO4 + 1 
      YGRGTEND_NL(NGRG_CPLO4)%CNAME=TRIM(YGRG_NL(JGFL)%CNAME)//'_tend'
    ENDIF
    IF (YGRG_NL(JGFL)%LASSIM) NGRG_ASSIM=NGRG_ASSIM + 1 
  ENDDO 
ENDIF

!*       5.2  FILL NGRBTRAC, NGRBTRACSFC and NGRBTCTRAC from Namelist input

NGRBTRAC = -999
NGRBTRACSFC = -999
NGRBTCTRAC = -999

IF(NTRAC > 0 ) THEN
  DO JGFL = 1, NTRAC
    NGRBTRAC(JGFL) = YTRAC_NL(JGFL)%IGRBCODE
    NGRBTRACSFC(JGFL) = YTRAC_NL(JGFL)%IGRIBSFC
    NGRBTCTRAC(JGFL) = YTRAC_NL(JGFL)%IGRIBTC
  ENDDO 
ENDIF

!     ------------------------------------------------------------------

!*       6. SOME PRINTINGS
!           --------------

IF (LTRCMFIX) THEN
  IF (LTRCMFBC) THEN
    IF (LTRCMFPR.OR.LTRCMFMG) THEN
      CALL ABOR1('SUGFL1: ONLY ONE MASS FIXER SHOULD BE TURNED ON!')
    ENDIF
    IF ( NOPTMFIX == 1 ) THEN
      WRITE(NULOUT,*) 'MODIFIED BERMEJO & CONDE FIXER USING ECMWF QM SCHEME IS ON'
    ELSEIF ( NOPTMFIX == 2 ) THEN
      WRITE(NULOUT,*) 'MODIFIED NON-QM BERMEJO & CONDE'
    ELSE
      WRITE(NULOUT,*) 'INVALID BERMEJO & CONDE FIXER OPTION NOPTMFIX:',NOPTMFIX
      WRITE(NULOUT,*) 'RESET TO NOPTMFIX=1'
    ENDIF
  ELSEIF (LTRCMFPR) THEN
    IF (LTRCMFBC.OR.LTRCMFMG) THEN
      CALL ABOR1('SUGFL1: ONLY ONE MASS FIXER SHOULD BE TURNED ON!')
    ENDIF
    IF ( NOPTMFIX == 1 ) THEN
      WRITE(NULOUT,*) 'PRIESTLEY MASS FIXING SCHEME IS ON - USING QM CUBIC LAGRANGE'
    ELSEIF ( NOPTMFIX == 2 ) THEN
      WRITE(NULOUT,*) 'PRIESTLEY MASS FIXING SCHEME IS ON - USING CUBIC LAGRANGE'
    ELSE
      WRITE(NULOUT,*) 'INVALID PRIESTLEY FIXER OPTION NOPTMFIX:',NOPTMFIX
      WRITE(NULOUT,*) 'RESET TO NOPTMFIX=1'
    ENDIF
  ELSEIF (LTRCMFMG) THEN
    IF (LTRCMFPR.OR.LTRCMFBC) THEN
      CALL ABOR1('SUGFL1: ONLY ONE MASS FIXER SHOULD BE TURNED ON!')
    ENDIF
    WRITE(NULOUT,*) 'JOHN MAC GREGOR MASS FIXING SCHEME IS ON'
  ENDIF
  IF ( NOPTVFE == 1 ) &
   &  WRITE(NULOUT,*) 'VERTICAL FE IS IN USE IN TOTAL MASS BUDGET CALCULATIONS'
ENDIF

!     ------------------------------------------------------------------

!*       7. ADDITIONAL SETTINGS FOR CHEMISTRY SURFACE FIELDS "CHEM"
!           -------------------------------------------------------

IF(NCHEM > 0 ) THEN

  DO JGFL = 1, NCHEM
    IF (YCHEM_NL(JGFL)%IGRIBDV  > 0 ) NCHEM_DV=NCHEM_DV + 1
    IF (YCHEM_NL(JGFL)%IGRIBSFC > 0 ) NCHEM_FLX=NCHEM_FLX + 1
    IF (YCHEM_NL(JGFL)%IGRIBTC  > 0 ) NCHEM_TC=NCHEM_TC + 1
    IF (YCHEM_NL(JGFL)%HENRYA   > 0 ) NCHEM_SCV=NCHEM_SCV + 1
    IF (YCHEM_NL(JGFL)%LASSIM       ) THEN
      NCHEM_ASSIM=NCHEM_ASSIM + 1
      IF (NCHEM_ASSIM >JPCHEM_ASSIM) CALL ABOR1('SUDIM1: Too many assimilated CHEM fields. Increase JPCHEM_ASSIM.')
      NGRBCHEM(NCHEM_ASSIM) = YCHEM_NL(JGFL)%IGRBCODE
    ENDIF
  ENDDO

  LCHEM_LIGHT=.FALSE.
  LCHEM_ACNOX=.FALSE.
  LCHEM_DIA=.FALSE.
  LCHEM_DIAC=.FALSE.
  LCHEM_JOUT=.FALSE.
  LCHEM_DDFLX=.FALSE.
  LCHEM_NOXADV=.FALSE.
  LCHEM_STMA=.FALSE.
  LTRCMFP=.TRUE.
  LTRCMFA_DIF=.FALSE.
  LTRCMFA_VER=.FALSE.
  LTRCMFA_LAP=.FALSE.
  LCHEM_ANAO3=.FALSE.
  LCHEM_0NOX=.FALSE.

  CALL POSNAM(NULNAM,'NAMCHEM')
  READ(NULNAM,NAMCHEM)

  WRITE(NULOUT,*) ' SUGFL1: printing NAMCHEM keys:'
  WRITE(NULOUT,'(A,L2,A,L2,A,L2,A,L2,A,L2)') &
   & '  LCHEM_LIGHT=',LCHEM_LIGHT, &
   & '  LCHEM_ACNOX=',LCHEM_ACNOX, &
   & '  LCHEM_DIA=',LCHEM_DIA, &
   & '  LCHEM_DIAC=',LCHEM_DIAC, &
   & '  LCHEM_JOUT=',LCHEM_JOUT
  WRITE(NULOUT,'(A,L2,A,L2,A,L2,A,L2,A,L2)') &
   & '  LCHEM_DDFLX=',LCHEM_DDFLX, &
   & '  LCHEM_NOXADV=',LCHEM_NOXADV, &
   & '  LCHEM_STMA=',LCHEM_STMA, &
   & '  LCHEM_ANAO3=',LCHEM_ANAO3, &
   & '  LCHEM_0NOX=',LCHEM_0NOX
  WRITE(NULOUT,'(A,L2,A,L2,A,L2,A,L2,A,L2)') &
   & '  LTRCMFP=',LTRCMFP, &
   & '  LTRCMFA_DIF=',LTRCMFA_DIF, &
   & '  LTRCMFA_VER=',LTRCMFA_VER, &
   & '  LTRCMFA_LAP=',LTRCMFA_LAP, &
   & '  LTRCMFIX_PS=',LTRCMFIX_PS

ELSE

  LCHEM_LIGHT=.FALSE.
  LCHEM_ACNOX=.FALSE.
  LCHEM_DIA=.FALSE.
  LCHEM_DIAC=.FALSE.
  LCHEM_JOUT=.FALSE.
  LCHEM_DDFLX=.FALSE.
  LCHEM_NOXADV=.FALSE.
  LCHEM_STMA=.FALSE.
  LTRCMFP=.TRUE.
  LTRCMFA_DIF=.FALSE.
  LTRCMFA_VER=.FALSE.
  LTRCMFA_LAP=.FALSE.
  LCHEM_ANAO3=.FALSE.
  LCHEM_0NOX=.FALSE.

  WRITE(NULOUT,*) ' SUGFL1: all NAMCHEM keys are set to F except LTRCMFP '

ENDIF

!     ------------------------------------------------------------------

!*       8. COMPUTE THE TOTAL NUMBER OF "GEMS" FIELDS.
!           ------------------------------------------

IF(NCHEM_ASSIM > 0 .AND. NGRG>0) THEN
  CALL ABOR1('SUDIM1: NCHEM_ASSIM > 0 when NGRG >0 not allowed. Turn off either C-IFS assimilation or GRG fields.')
ENDIF
NGEMS=NGHG+NGRG+NAERO+NTRAC+NCHEM_ASSIM


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGFL1',1,ZHOOK_HANDLE)
END SUBROUTINE SUGFL1
