SUBROUTINE UPDVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,&
 & KTFPP,KTFPH,KTFPTH,KTFPPV,KTFPS,KTFPI,KTFPF,KOFP2F,&
 & KOFPP,KOFPH,KOFPTH,KOFPPV,KOFPS,KOFPI,KOFPF,&
 & KAFPP,KAFPH,KAFPT,KAFPV,KAFPS,KAFPI,KAFPF,KOFP2A,&
 & KCPFP,KCHFP,KCTFP,KCVFP,KCSFP,KCIFP,KCFFP,KC2FP,&
 & KPFP,KHFP,KTFP,KVFP,KSFP,KIFP,KFFP,&
 & KIPFP,KIHFP,KITFP,KIVFP,KISFP,KIIFP,KIFFP,KI2FP,&
 & LDLOWPASS, &
 & PLEV,KFPLEV)

!**** *UPDVPOS*  - UPDATE COMMON YOMVPOS

!     PURPOSE.
!     --------
!        Update common YOMVPOS which contains control variables
!        for vertical post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *UPDVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           KFPCONF : configuration of the post-processing :
!                     0 : vertical interpolation only (<CFPFMT='MODEL'>)
!                     1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!                     2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)
!    LDHPOS  : .true. if any horizontal post-processing
!        CDCONF    : configuration of work                     (input)
!        KFPDOM : number of subdomains
!     KTFPP  : total number of fields in P levels
!     KTFPH  : total number of fields in H levels
!     KTFPTH : total number of fields in THETA levels
!     KTFPPV : total number of fields in PV levels
!     KTFPS  : total number of fields in eta levels
!     KTFPI  : total number of fields in T levels

!     KOFPP  : total number of P levels for each field
!     KOFPH  : total number of H levels for each field
!     KOFPTH : total number of THETA levels for each field
!     KOFPPV : total number of PV levels for each field
!     KOFPS  : total number of eta levels for each field
!     KOFPI  : total number of T levels for each field

!     KAFPP  : total number of subdomains for each P level of each field
!     KAFPH  : total number of subdomains for each H level of each field
!     KAFPT  : total number of subdomains for each THETA level of each field
!     KAFPV  : total number of subdomains for each PV level of each field
!     KAFPS  : total number of subdomains for each eta level of each field
!     KAFPI  : total number of subdomains for each T level of each field

!     KOFP2F : total number of 2D fields
!     KOFP2A : total number of subdomains for each 2D field

!     KCPFP : field pointers in P levels
!     KCHFP : field pointers in H levels
!     KCTFP : field pointers in THETA levels
!     KCVFP : field pointers in PV levels
!     KCSFP : field pointers in eta levels
!     KCIFP : field pointers in T levels

!     KPFP : P level pointers for each field
!     KHFP : H level pointers for each field
!     KTFP : THETA level pointers for each field
!     KVFP : PV level pointers for each field
!     KSFP : eta level pointers for each field
!     KIFP : T level pointers for each field

!     KIPFP : subdomain index for each P level of each field
!     KIHFP : subdomain index for each H level of each field
!     KITFP : subdomain index for each THETA level of each field
!     KIVFP : subdomain index for each PV level of each field
!     KISFP : subdomain index for each eta level of each field
!     KIIFP : subdomain index for each eta level of each field

!     KC2FP : 2-D field pointers
!     KI2FP : subdomain index for each 2D field

!        LDLOWPASS  : .T. if any low-pass filter active

!     ==== 3D VARIABLES ===

!     PLEV    : values of post-processing levels
!     KFPLEV  : number of post-processing levels

!     ==== 2D VARIABLES ===

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-09 configuration for bi-dimensional fields revisited
!      R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 22-Aug-2012 cfpfmt=model replaced by nfpos
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      R. El Khatib 09-Aug-2013 Bugfix
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 03-Mar-2015 Bugfix for the cases when only 2D fields are requested
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE TYPE_FPFIELDS, ONLY : TFPFIELDS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCONF
LOGICAL           ,INTENT(IN)    :: LDHPOS
TYPE (TFPFIELDS), INTENT(IN)     :: YDFPFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPDOM
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPXLV
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPP
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPH
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPTH
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPPV
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPS
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPI
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFPF
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFP2F
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPP(YDFPFIELDS%NFP3DFP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPH(YDFPFIELDS%NFP3DFH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPTH(YDFPFIELDS%NFP3DFT)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPPV(YDFPFIELDS%NFP3DFV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPS(YDFPFIELDS%NFP3DFS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPI(YDFPFIELDS%NFP3DFI)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFPF(YDFPFIELDS%NFP3DFF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPP(YDFPFIELDS%NFP3P,YDFPFIELDS%NFP3DFP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPH(YDFPFIELDS%NFP3H,YDFPFIELDS%NFP3DFH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPT(YDFPFIELDS%NFP3TH,YDFPFIELDS%NFP3DFT)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPV(YDFPFIELDS%NFP3PV,YDFPFIELDS%NFP3DFV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPS(YDFPFIELDS%NFP3S,YDFPFIELDS%NFP3DFS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPI(YDFPFIELDS%NFP3I,YDFPFIELDS%NFP3DFI)
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPF(YDFPFIELDS%NFP3F,YDFPFIELDS%NFP3DFF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KOFP2A(YDFPFIELDS%NFP2DF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCPFP(YDFPFIELDS%NFP3DFP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCHFP(YDFPFIELDS%NFP3DFH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCTFP(YDFPFIELDS%NFP3DFT)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCVFP(YDFPFIELDS%NFP3DFV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCSFP(YDFPFIELDS%NFP3DFS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCIFP(YDFPFIELDS%NFP3DFI)
INTEGER(KIND=JPIM),INTENT(IN)    :: KCFFP(YDFPFIELDS%NFP3DFF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KC2FP(YDFPFIELDS%NFP2DF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KPFP(YDFPFIELDS%NFP3P,YDFPFIELDS%NFP3DFP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KHFP(YDFPFIELDS%NFP3H,YDFPFIELDS%NFP3DFH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KTFP(YDFPFIELDS%NFP3TH,YDFPFIELDS%NFP3DFT)
INTEGER(KIND=JPIM),INTENT(IN)    :: KVFP(YDFPFIELDS%NFP3PV,YDFPFIELDS%NFP3DFV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSFP(YDFPFIELDS%NFP3S,YDFPFIELDS%NFP3DFS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIFP(YDFPFIELDS%NFP3I,YDFPFIELDS%NFP3DFI)
INTEGER(KIND=JPIM),INTENT(IN)    :: KFFP(YDFPFIELDS%NFP3F,YDFPFIELDS%NFP3DFF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIPFP(KFPDOM,YDFPFIELDS%NFP3P,YDFPFIELDS%NFP3DFP)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIHFP(KFPDOM,YDFPFIELDS%NFP3H,YDFPFIELDS%NFP3DFH)
INTEGER(KIND=JPIM),INTENT(IN)    :: KITFP(KFPDOM,YDFPFIELDS%NFP3TH,YDFPFIELDS%NFP3DFT)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIVFP(KFPDOM,YDFPFIELDS%NFP3PV,YDFPFIELDS%NFP3DFV)
INTEGER(KIND=JPIM),INTENT(IN)    :: KISFP(KFPDOM,YDFPFIELDS%NFP3S,YDFPFIELDS%NFP3DFS)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIIFP(KFPDOM,YDFPFIELDS%NFP3I,YDFPFIELDS%NFP3DFI)
INTEGER(KIND=JPIM),INTENT(IN)    :: KIFFP(KFPDOM,YDFPFIELDS%NFP3F,YDFPFIELDS%NFP3DFF)
INTEGER(KIND=JPIM),INTENT(IN)    :: KI2FP(KFPDOM,YDFPFIELDS%NFP2DF)
LOGICAL           ,INTENT(IN)    :: LDLOWPASS
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLEV(KFPXLV)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KFPLEV
REAL(KIND=JPRB) :: ZRFP3S(YDFPFIELDS%NFP3S)

! LLSURF = .TRUE. to compute surface fields in this configuration
LOGICAL :: LLSURF

INTEGER(KIND=JPIM) :: JLEV

CHARACTER(LEN=1) :: CL2VH ! configuration for surface-independent 2D fields
CHARACTER(LEN=1) :: CL2CP ! configuration for surface-dependent 2D fields
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "suvpos.intfb.h"

!     ------------------------------------------------------------------

!*       1.    SELECT SCAN FOR SURFACE FIELDS
!              ------------------------------

IF (LHOOK) CALL DR_HOOK('UPDVPOS',0,ZHOOK_HANDLE)
ASSOCIATE(RFP3P=>YDFPFIELDS%RFP3P, RFP3H=>YDFPFIELDS%RFP3H, RFP3TH=>YDFPFIELDS%RFP3TH, RFP3PV=>YDFPFIELDS%RFP3PV, &
 & NRFP3S=>YDFPFIELDS%NRFP3S, NFP2DF=>YDFPFIELDS%NFP2DF, RFP3F=>YDFPFIELDS%RFP3F, NFP3DFS=>YDFPFIELDS%NFP3DFS, &
 & NFP3DFP=>YDFPFIELDS%NFP3DFP, NFP3DFT=>YDFPFIELDS%NFP3DFT, NFP3DFH=>YDFPFIELDS%NFP3DFH, NFP3DFV=>YDFPFIELDS%NFP3DFV, &
 & NFP3DFF=>YDFPFIELDS%NFP3DFF, NFP3P=>YDFPFIELDS%NFP3P, NFP3H=>YDFPFIELDS%NFP3H, NFP3TH=>YDFPFIELDS%NFP3TH, &
 & NFP3PV=>YDFPFIELDS%NFP3PV, NFP3S=>YDFPFIELDS%NFP3S, NFP3F=>YDFPFIELDS%NFP3F, RFP3I=>YDFPFIELDS%RFP3I, &
 & NFP3DFI=>YDFPFIELDS%NFP3DFI, NFP3I=>YDFPFIELDS%NFP3I, LFPECMODELGRIB=>YDFPFIELDS%LFPECMODELGRIB)

! The purpose of this piece of code is to attribute the 2D fields to a 3D pp step in
! order to save computational time ; otherwise we would need 2 supplementary pp
! steps : one for 2D surface-independent fields (like msl pressure) and one for the 2D
! surface-dependent fields (like surface pressure).
! The trick (yes it is tricky) is to "guess" if the pp request is for a change
! of geometry (then we prefer the pp on eta levels) or for backend
! post-processing (then we prefer the pp on pressure levels).
IF (KFPCONF /=1) THEN
  IF (NFP3S > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='E'
    ELSE
      CL2VH='S'
    ENDIF
  ELSEIF(NFP3H > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='Z'
    ELSE
      CL2VH='H'
    ENDIF
  ELSEIF(NFP3F > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='L'
    ELSE
      CL2VH='F'
    ENDIF
  ELSEIF (NFP3P > 0 .OR. (NFP3TH == 0 .AND. NFP3PV == 0 .AND. NFP3I == 0)) THEN
    CL2VH='B'
  ELSEIF(NFP3TH > 0) THEN
    CL2VH='T'
  ELSEIF(NFP3PV > 0) THEN
    CL2VH='V'
  ELSEIF(NFP3I > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='D'
    ELSE
      CL2VH='K'
    ENDIF
  ELSE ! no upper air pp => arbitrary scan type
    IF (LDHPOS) THEN
      CL2VH='E'
    ELSE
      CL2VH='S'
    ENDIF
  ENDIF
  CL2CP=CL2VH
ELSE
  IF (NFP3P > 0 .OR. (NFP3TH == 0 .AND. NFP3PV == 0 .AND. NFP3I == 0) ) THEN
    CL2VH='B'
  ELSEIF(NFP3TH > 0) THEN
    CL2VH='T'
  ELSEIF(NFP3PV > 0) THEN
    CL2VH='V'
  ELSEIF(NFP3I > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='D'
    ELSE
      CL2VH='K'
    ENDIF
  ELSEIF(NFP3H > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='Z'
    ELSE
      CL2VH='H'
    ENDIF
  ELSEIF (NFP3S > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='E'
    ELSE
      CL2VH='S'
    ENDIF
  ELSEIF (NFP3F > 0) THEN
    IF (LDHPOS) THEN
      CL2VH='L'
    ELSE
      CL2VH='F'
    ENDIF
  ELSE ! no upper air pp => arbitrary scan type
    CL2VH='B'
  ENDIF
  IF(NFP3H > 0) THEN
    IF (LDHPOS) THEN
      CL2CP='Z'
    ELSE
      CL2CP='H'
    ENDIF
  ELSEIF (NFP3S > 0) THEN
    IF (LDHPOS) THEN
      CL2CP='E'
    ELSE
      CL2CP='S'
    ENDIF
  ELSEIF (NFP3F > 0) THEN
    IF (LDHPOS) THEN
      CL2CP='L'
    ELSE
      CL2CP='F'
    ENDIF
  ELSEIF(NFP3I > 0) THEN
    IF (LDHPOS) THEN
      CL2CP='D'
    ELSE
      CL2CP='K'
    ENDIF
  ELSE ! no upper air pp => arbitrary scan type
    IF (LDHPOS) THEN
      CL2CP='Z'
    ELSE
      CL2CP='H'
    ENDIF
  ENDIF
ENDIF

LLSURF = (CDCONF == CL2VH .OR. CDCONF == CL2CP)

! The following statements are there because of obscure historical reasons
! At ECMWF we can't store spectral fields as level type surface so some
! spectral fields (151 and 152) are arbitrarely stored at pressure level 1000mb
IF (LFPECMODELGRIB) THEN
  IF (CDCONF == 'B') LLSURF=.TRUE.
ENDIF

!*       2.    INITIALIZE REQUEST FOR A GIVEN LEVEL TYPE
!              -----------------------------------------

DO JLEV=1,NFP3S
  ZRFP3S(JLEV)=REAL(NRFP3S(JLEV),JPRB)
ENDDO

IF     (CDCONF == 'B') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3P,NFP3P,KC2FP,KOFP2F,KCPFP,KTFPP,KPFP,KOFPP,&
   & PLEV,KFPLEV,KAFPP,KOFP2A,KIPFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'H') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3H,NFP3H,KC2FP,KOFP2F,KCHFP,KTFPH,KHFP,KOFPH,&
   & PLEV,KFPLEV,KAFPH,KOFP2A,KIHFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'Z') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3H,NFP3H,KC2FP,KOFP2F,KCHFP,KTFPH,KHFP,KOFPH,&
   & PLEV,KFPLEV,KAFPH,KOFP2A,KIHFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'V') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3PV,NFP3PV,KC2FP,KOFP2F,KCVFP,KTFPPV,KVFP,KOFPPV,&
   & PLEV,KFPLEV,KAFPV,KOFP2A,KIVFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'T') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3TH,NFP3TH,KC2FP,KOFP2F,KCTFP,KTFPTH,KTFP,KOFPTH,&
   & PLEV,KFPLEV,KAFPT,KOFP2A,KITFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'E') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,ZRFP3S,NFP3S,KC2FP,KOFP2F,KCSFP,KTFPS,KSFP,KOFPS,&
   & PLEV,KFPLEV,KAFPS,KOFP2A,KISFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'S') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,ZRFP3S,NFP3S,KC2FP,KOFP2F,KCSFP,KTFPS,KSFP,KOFPS,&
   & PLEV,KFPLEV,KAFPS,KOFP2A,KISFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'K') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3I,NFP3I,KC2FP,KOFP2F,KCIFP,KTFPI,KIFP,KOFPI,&
   & PLEV,KFPLEV,KAFPI,KOFP2A,KIIFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'L') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3F,NFP3F,KC2FP,KOFP2F,KCFFP,KTFPF,KFFP,KOFPF,&
   & PLEV,KFPLEV,KAFPF,KOFP2A,KIFFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'D') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3I,NFP3I,KC2FP,KOFP2F,KCIFP,KTFPI,KIFP,KOFPI,&
   & PLEV,KFPLEV,KAFPI,KOFP2A,KIIFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'F') THEN
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,RFP3F,NFP3F,KC2FP,KOFP2F,KCFFP,KTFPF,KFFP,KOFPF,&
   & PLEV,KFPLEV,KAFPF,KOFP2A,KIFFP,KI2FP,LLSURF,LDLOWPASS)
ELSEIF (CDCONF == 'M') THEN
! This is the internal configuration to select the model
! primitive variables for horizontal interpolations
! Note that many arguments are useless
  CALL SUVPOS(KFPCONF,LDHPOS,YDFPFIELDS,KFPDOM,KFPXLV,KFLEVG,CDCONF,ZRFP3S,NFP3S,KC2FP,KOFP2F,KCSFP,KTFPS,KSFP,KOFPS,&
   & PLEV,KFPLEV,KAFPS,KOFP2A,KISFP,KI2FP,LLSURF,LDLOWPASS)
ELSE
  CALL ABOR1('UPDVPOS : UNKNOWN CDCONF')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('UPDVPOS',1,ZHOOK_HANDLE)
END SUBROUTINE UPDVPOS
