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
!      F. Vana & M. Kharoutdinov 09-Feb-2015 CRM fields
!      S. Remy 28 Jan 2015 add biomass burning emissions injection heights

!     ----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULNAM, NULOUT
USE YOMCT0   , ONLY : LECMWF
USE YOMDYNA  , ONLY : LSLDIA
USE YOM_YGFL , ONLY : YGFL, JPCHEM_ASSIM, TYPE_GFL_NAML
USE YOMCHEM  , ONLY : YRCHEM
USE YOMGRIB, ONLY : NGRBTRAC, NGRBTRACSFC, NGRBTCTRAC, NGRBCHEM
USE CRMDIMS, ONLY : CRMBUFSIZE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

CHARACTER(LEN=10) :: CHEM_SCHEME 
LOGICAL, POINTER :: LCHEM_DIA, LCHEM_DDFLX, LCHEM_ACNOX, LCHEM_LIGHT, &
 & LCHEM_DIAC, LCHEM_NOXADV, LCHEM_STMA, LCHEM_ANAO3, LCHEM_JOUT, LCHEM_0NOX, LCHEM_HTAP, LCHEM_TROPO,  &
 & LCHEM_WDFR, LCHEM_CSHAPE

#include "namchem.nam.h"

!     ------------------------------------------------------------------

TYPE(TYPE_GFL_NAML), POINTER :: YQ_NL, YI_NL, YL_NL, &
 & YLCONV_NL, YICONV_NL, YRCONV_NL, YSCONV_NL, YIRAD_NL, YLRAD_NL, &
 & YS_NL, YR_NL, YG_NL, YH_NL, YTKE_NL, YTTE_NL, YA_NL, YO3_NL, YSRC_NL, &
 & YMXL_NL, YSHTUR_NL, YFQTUR_NL, YFSTUR_NL, YCPF_NL, YSPF_NL, YCVGQ_NL, YQVA_NL, &
 & YGHG_NL(:), YCHEM_NL(:), YAERO_NL(:), &
 & YTRAC_NL(:), YERA40_NL(:), YNOGW_NL(:), YSLDIA_NL(:), YLRCH4_NL, &
 & YAEROUT_NL(:), YUVP_NL(:), YRKTH_NL, YRKTQV_NL, YRKTQC_NL, &
 & YPHYS_NL(:), YSDSAT_NL, YCVV_NL, YFORC_NL(:), YEZDIAG_NL(:), YEXT_NL(:), &
 & YUOM_NL, YUAL_NL, YDOM_NL, YDAL_NL, YUEN_NL, YUNEBH_NL, &
 & YEFB1_NL, YEFB2_NL, YEFB3_NL, YCRM_NL(:)
INTEGER(KIND=JPIM), POINTER :: NGFL_EXT, NGHG, NAERO, NTRAC, NCHEM, &
 & NACTAERO, NERA40, NOPTMFBC, NOPTMFPR, NOPTVFE, NOPTNEGFIX, NMFDIAGLEV, &
 & NGFL_FORC, NGFL_EZDIAG, NSLDIA, NAEROUT, NUVP, NCRM
LOGICAL, POINTER :: LGHGRTTOV, LAEROSFC, LAERODIU, LCO2SFC, LFIRE, LINJ, LINJ_CHEM, LCH4SFC, &
 & LTRCMFIX, LTRCMFIX_PS, LTRCMFBC, LTRCMFPR, LTRCMFMG, LEXTRADF, LAEROUT, LUVPOUT, &
 & LTRCMFP, LTRCMFA_DIF, LTRCMFA_VER, LTRCMFA_LAP, LQM3DCONS
REAL(KIND=JPRB), POINTER :: RCH4CONST

#include "namgfl.nam.h"

!     ------------------------------------------------------------------

#include "posnam.intfb.h"
#include "suctrl_gflattr.intfb.h"
#include "sudefo_gflattr.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGFL1',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM_ASSIM=>YGFL%NCHEM_ASSIM, NCHEM_DV=>YGFL%NCHEM_DV, &
 & NCHEM_FLX=>YGFL%NCHEM_FLX, NCHEM_TC=>YGFL%NCHEM_TC, &
 & NCHEM_SCV=>YGFL%NCHEM_SCV, &
 & NGEMS=>YGFL%NGEMS, NGFL_PHYS=>YGFL%NGFL_PHYS, &
 & NSLDIAGP=>YGFL%NSLDIAGP)

! Associate pointers for variables in namelist NAMCHEM
LCHEM_DIA      => YRCHEM%LCHEM_DIA
LCHEM_DDFLX    => YRCHEM%LCHEM_DDFLX
LCHEM_ACNOX    => YRCHEM%LCHEM_ACNOX
LCHEM_LIGHT    => YRCHEM%LCHEM_LIGHT
LCHEM_DIAC     => YRCHEM%LCHEM_DIAC
LCHEM_NOXADV   => YRCHEM%LCHEM_NOXADV
LCHEM_STMA     => YRCHEM%LCHEM_STMA
LCHEM_ANAO3    => YRCHEM%LCHEM_ANAO3 
LCHEM_JOUT     => YRCHEM%LCHEM_JOUT
LCHEM_0NOX     => YRCHEM%LCHEM_0NOX 
LCHEM_HTAP     => YRCHEM%LCHEM_HTAP
RCH4CONST      => YRCHEM%RCH4CONST
LCHEM_TROPO    => YRCHEM%LCHEM_TROPO
LCHEM_WDFR     => YRCHEM%LCHEM_WDFR
LCHEM_CSHAPE   => YRCHEM%LCHEM_CSHAPE

! Associate pointers for variables in namelist NAMGFL
YQ_NL          => YGFL%YQ_NL
YI_NL          => YGFL%YI_NL
YL_NL          => YGFL%YL_NL
YLCONV_NL      => YGFL%YLCONV_NL
YICONV_NL      => YGFL%YICONV_NL
YRCONV_NL      => YGFL%YRCONV_NL
YSCONV_NL      => YGFL%YSCONV_NL
YIRAD_NL       => YGFL%YIRAD_NL
YLRAD_NL       => YGFL%YLRAD_NL
YS_NL          => YGFL%YS_NL
YR_NL          => YGFL%YR_NL
YG_NL          => YGFL%YG_NL
YH_NL          => YGFL%YH_NL
YTKE_NL        => YGFL%YTKE_NL
YTTE_NL        => YGFL%YTTE_NL
YEFB1_NL       => YGFL%YEFB1_NL
YEFB2_NL       => YGFL%YEFB2_NL
YEFB3_NL       => YGFL%YEFB3_NL
YA_NL          => YGFL%YA_NL
YO3_NL         => YGFL%YO3_NL
YSRC_NL        => YGFL%YSRC_NL
YMXL_NL        => YGFL%YMXL_NL
YSHTUR_NL      => YGFL%YSHTUR_NL
YFQTUR_NL      => YGFL%YFQTUR_NL
YFSTUR_NL      => YGFL%YFSTUR_NL
YCPF_NL        => YGFL%YCPF_NL
YSPF_NL        => YGFL%YSPF_NL
YCVGQ_NL       => YGFL%YCVGQ_NL
YQVA_NL        => YGFL%YQVA_NL
YGHG_NL        => YGFL%YGHG_NL
YCHEM_NL       => YGFL%YCHEM_NL
YAERO_NL       => YGFL%YAERO_NL
YTRAC_NL       => YGFL%YTRAC_NL
YERA40_NL      => YGFL%YERA40_NL
YNOGW_NL       => YGFL%YNOGW_NL
YSLDIA_NL      => YGFL%YSLDIA_NL
YLRCH4_NL      => YGFL%YLRCH4_NL
YAEROUT_NL     => YGFL%YAEROUT_NL
YUVP_NL        => YGFL%YUVP_NL
YRKTH_NL       => YGFL%YRKTH_NL
YRKTQV_NL      => YGFL%YRKTQV_NL
YRKTQC_NL      => YGFL%YRKTQC_NL
YPHYS_NL       => YGFL%YPHYS_NL
YSDSAT_NL      => YGFL%YSDSAT_NL
YCVV_NL        => YGFL%YCVV_NL
YFORC_NL       => YGFL%YFORC_NL
YEZDIAG_NL     => YGFL%YEZDIAG_NL
YEXT_NL        => YGFL%YEXT_NL
YCRM_NL        => YGFL%YCRM_NL
YUOM_NL        => YGFL%YUOM_NL
YUAL_NL        => YGFL%YUAL_NL
YDOM_NL        => YGFL%YDOM_NL
YDAL_NL        => YGFL%YDAL_NL
YUEN_NL        => YGFL%YUEN_NL
YUNEBH_NL      => YGFL%YUNEBH_NL
YDOM_NL        => YGFL%YDOM_NL
NGFL_EXT       => YGFL%NGFL_EXT
NGHG           => YGFL%NGHG
NAERO          => YGFL%NAERO
NCRM           => YGFL%NCRM
NTRAC          => YGFL%NTRAC
NCHEM          => YGFL%NCHEM
NACTAERO       => YGFL%NACTAERO
NERA40         => YGFL%NERA40
NOPTMFBC       => YGFL%NOPTMFBC
NOPTMFPR       => YGFL%NOPTMFPR
NOPTVFE        => YGFL%NOPTVFE
NOPTNEGFIX     => YGFL%NOPTNEGFIX
NMFDIAGLEV     => YGFL%NMFDIAGLEV
NGFL_FORC      => YGFL%NGFL_FORC
NGFL_EZDIAG    => YGFL%NGFL_EZDIAG 
NSLDIA         => YGFL%NSLDIA
NAEROUT        => YGFL%NAEROUT
NUVP           => YGFL%NUVP
LGHGRTTOV      => YGFL%LGHGRTTOV
LAEROSFC       => YGFL%LAEROSFC
LAERODIU       => YGFL%LAERODIU
LCO2SFC        => YGFL%LCO2SFC
LFIRE          => YGFL%LFIRE
LINJ           => YGFL%LINJ
LINJ_CHEM      => YGFL%LINJ_CHEM
LCH4SFC        => YGFL%LCH4SFC
LTRCMFIX       => YGFL%LTRCMFIX
LTRCMFIX_PS    => YGFL%LTRCMFIX_PS
LTRCMFBC       => YGFL%LTRCMFBC
LTRCMFPR       => YGFL%LTRCMFPR
LTRCMFMG       => YGFL%LTRCMFMG
LTRCMFP        => YGFL%LTRCMFP
LTRCMFA_DIF    => YGFL%LTRCMFA_DIF
LTRCMFA_VER    => YGFL%LTRCMFA_VER
LTRCMFA_LAP    => YGFL%LTRCMFA_LAP
LEXTRADF       => YGFL%LEXTRADF
LAEROUT        => YGFL%LAEROUT
LUVPOUT        => YGFL%LUVPOUT  
LQM3DCONS      => YGFL%LQM3DCONS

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
NAERO=0
NCRM=CRMBUFSIZE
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

LGHGRTTOV=.FALSE.
LAEROUT=.FALSE.
LUVPOUT=.FALSE.
LAEROSFC=.FALSE.
LAERODIU=.FALSE.
LCO2SFC=.FALSE.
LFIRE=.FALSE.
LINJ=.FALSE.
LINJ_CHEM=.FALSE.
LCH4SFC=.FALSE.
LTRCMFIX=.FALSE.
LTRCMFIX_PS=.FALSE.
LTRCMFBC=.FALSE.
LEXTRADF=.FALSE.
LTRCMFPR=.FALSE.
LTRCMFMG=.FALSE.
LTRCMFP=.FALSE.
LTRCMFA_DIF=.FALSE.
LTRCMFA_VER=.FALSE.
LTRCMFA_LAP=.FALSE.
NOPTMFBC=1
NOPTMFPR=1
NOPTNEGFIX=1
NOPTVFE=0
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

LTRCMFIX=LTRCMFP.OR.LTRCMFMG.OR.LTRCMFBC.OR.LTRCMFPR.OR.LTRCMFA_DIF.OR. &
   &     LTRCMFA_VER.OR.LTRCMFA_LAP

!     ------------------------------------------------------------------

!*       3. CHECKINGS.
!           ----------

CALL SUCTRL_GFLATTR

!     ------------------------------------------------------------------

!*       5. FILL SOME GRIB CODES FOR TRAC.
!           -----------------------------------

!*       5.1  FILL NGRBTRAC, NGRBTRACSFC and NGRBTCTRAC from Namelist input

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
    WRITE(NULOUT,*) 'BERMEJO & CONDE MASS FIXING SCHEME IS ON'
  ELSEIF (LTRCMFPR) THEN
    WRITE(NULOUT,*) 'PRIESTLEY MASS FIXING SCHEME IS ON'
  ELSEIF (LTRCMFMG) THEN
    WRITE(NULOUT,*) 'MAC GREGOR MASS FIXING SCHEME IS ON'
  ELSEIF (LTRCMFP) THEN
    WRITE(NULOUT,*) 'PROPORTIONAL MASS FIXING SCHEME IS ON'
  ENDIF
  IF ( NOPTVFE == 1 ) &
   &  WRITE(NULOUT,*) 'VERTICAL FE IS IN USE IN TOTAL MASS BUDGET CALCULATIONS'
ENDIF

WRITE(NULOUT,'(A,L2,A,L2,A,L2,A,L2,A,L2,A,L2)') &
  & '  LTRCMFP=',LTRCMFP,         &
  & '  LTRCMFBC=',LTRCMFBC,       &
  & '  LTRCMFPR=',LTRCMFPR,       &
  & '  LTRCMFMG=',LTRCMFMG,       &
  & '  LTRCMFA_DIF=',LTRCMFA_DIF, &
  & '  LTRCMFIX_PS=',LTRCMFIX_PS

!     ------------------------------------------------------------------

!*       7. ADDITIONAL SETTINGS FOR CHEMISTRY SURFACE FIELDS "CHEM"
!           -------------------------------------------------------

NGRBCHEM = -999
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
  LTRCMFP=.TRUE.
  LTRCMFA_DIF=.FALSE.
  LTRCMFA_VER=.FALSE.
  LTRCMFA_LAP=.FALSE.
  LCHEM_JOUT=.FALSE.
  LCHEM_DDFLX=.FALSE.
  LCHEM_NOXADV=.FALSE.
  LCHEM_STMA=.FALSE.
  LCHEM_ANAO3=.FALSE.
  LCHEM_0NOX=.FALSE.
  LCHEM_HTAP=.FALSE.
  LCHEM_TROPO=.FALSE.
  RCH4CONST=-9999.9_JPRB

  CALL POSNAM(NULNAM,'NAMCHEM')
  READ(NULNAM,NAMCHEM)

  ! To workaround a PGI compiler bug, CHEM_SCHEME is not a pointer into YRCHEM.
  YRCHEM%CHEM_SCHEME  = CHEM_SCHEME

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
   & '  LCHEM_0NOX=',LCHEM_0NOX, &
   & '  LCHEM_HTAP=',LCHEM_HTAP , &
   & '  LCHEM_TROPO=',LCHEM_TROPO

  IF (LCHEM_HTAP)  WRITE(NULOUT,'(A,f10.3)') ' CONST CH4 in PPB VMR ', RCH4CONST*1.0E9_JPRB 

ELSE

  LCHEM_LIGHT=.FALSE.
  LCHEM_ACNOX=.FALSE.
  LCHEM_DIA=.FALSE.
  LCHEM_DIAC=.FALSE.
  LCHEM_JOUT=.FALSE.
  LCHEM_DDFLX=.FALSE.
  LCHEM_NOXADV=.FALSE.
  LCHEM_STMA=.FALSE.
  LCHEM_ANAO3=.FALSE.
  LCHEM_0NOX=.FALSE.
  LCHEM_HTAP=.FALSE.
  LCHEM_TROPO=.FALSE.
  RCH4CONST=-9999.9_JPRB

  WRITE(NULOUT,*) ' SUGFL1: all NAMCHEM keys are set to F '

ENDIF

!     ------------------------------------------------------------------

!*       8. COMPUTE THE TOTAL NUMBER OF "GEMS" FIELDS.
!           ------------------------------------------

NGEMS=NGHG+NAERO+NTRAC+NCHEM_ASSIM


!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGFL1',1,ZHOOK_HANDLE)
END SUBROUTINE SUGFL1
