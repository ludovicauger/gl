SUBROUTINE SUFPDIM(KFPGT1,KFPAUXB,KFPSPA,KFPSPD,KFPSPB,KFPGT0B,&
                   &KFPDYNB,KFPLEI,KFPLED,KAFPOS,KFPXLEV)


#include "tsmbkind.h"

USE FULLPOS_TYPES, ONLY : ALLOCATE_FULLPOS_REQUEST, &
                         &DEALLOCATE_FULLPOS_REQUEST
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMDIM   , ONLY : NFPASS   ,NFLEVG
USE PARFPOS  , ONLY : JPOSDYN  ,JPOS3P   ,JPOS3H   ,&
            &JPOS3TH  ,JPOS3PV  ,JPOS3S
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,NFP3DF   ,NFP2DF   ,&
            &NFP3DFS  ,NFP3DFP  ,NFP3DFH  ,NFP3DFT  ,NFP3DFV  ,&
            &NFP3P    ,NFP3H    ,NFP3TH   ,NFP3PV   ,NFP3S    ,&
            &LFPHUM   ,LFPWAT   ,LFPICE   ,LFPCFR   ,LFPO3    ,&
            &LFPNHPD  ,LFPNHVD  ,LFPNHVW  ,LFPUVDZ
USE YOMAFN   , ONLY : TFP_LNSP ,TFP_SP   ,TFP_FIS  ,TFP_U    ,TFP_V    ,&
           &TFP_T    ,TFP_Q    ,TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_O3MX ,&
           &TFP_VW   ,TFP_WWS  ,TFP_PD   ,TFP_SCVA ,TFP_DYNDS   
USE YOMCT0B  , ONLY : LECMWF

#ifdef DOC

!**** *SUFPDIM*  - INITIALIZE FULL-POS DIMENSIONING FOR DYNAMICS

!     PURPOSE.
!     --------
!        Computes number of derived/underived fields,
!        number of fitted/unfitted fields,number of scalar/vector fields
!        as if for a given post-processing time step, all the fields were
!        requested at all levels for all subdomains.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDIM*

!        EXPLICIT ARGUMENTS
!        --------------------
! KFPGT1 : max. number of fields to be vertically post-processed
! KFPAUXB: max. number of vertically post-processed fields to remain unfited
! KFPSPA : max. number of underived vertically pp. fields to be fited
! KFPSPD : max. number of derived vertically pp. fields to be fited, given one
!          horizontal subdomain.
! KFPSPB : max. number of derived vertically pp. fields to be fited, given the
!          max. number of horizontal subdomains.
! KFPGT0B: max. number of fields to be horizontally post-processed
! KFPDYNB: max. number of post-processed dynamic fields.
! KFPLEI : max. number of useful fields in the working arrays for the inverse
!          Legendre transforms.
! KFPLED : max. number of fields computed from wind in the working arrays for
!          the direct Legendre transforms.
! KAFPOS : number of fields in buffer containing the horizontally interpolated model fields
! KFPXLEV: max. number of post-processing levels


!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPC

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-01-20 Thierry Bergot (spectral filtering for all
!                   fields in PV levels except wind component and Psi/Khi)
!        R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib : 98-08-14 reestablish missing preliminary scan 'M' if 
!                       post-processing on height or eta levels exists.
!        R. El Khatib 98-08-14 Simplify scan controls
!        R. El Khatib : 99-03-09 Simplify fullpos control
!        D.Dent       99-05-06 Support for log surface pressure
!        R. El Khatib : 00-08-18 derived types
!  x     D. Dent      00-04-12 Support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN) :: KFPXLEV
INTEGER_M, INTENT(OUT) :: KFPSPA, KFPSPB
INTEGER_M, INTENT(OUT) :: KFPSPD,  KFPLED,  KFPLEI,  KFPGT1, KFPGT0B
INTEGER_M, INTENT(OUT) :: KFPAUXB, KFPDYNB, KAFPOS


!     ==== DUMMY FOR YOM4FPOS ===

!     ITFPP  : total number of fields in P levels
!     ITFPH  : total number of fields in H levels
!     ITFPTH : total number of fields in THETA levels
!     ITFPPV : total number of fields in PV levels
!     ITFPS  : total number of fields in eta levels

!     IOFPP  : total number of P levels for each field
!     IOFPH  : total number of H levels for each field
!     IOFPTH : total number of THETA levels for each field
!     IOFPPV : total number of PV levels for each field
!     IOFPS  : total number of eta levels for each field

!     IAFPP  : total number of subdomains for each P level of each field
!     IAFPH  : total number of subdomains for each H level of each field
!     IAFPT  : total number of subdomains for each THETA level of each field
!     IAFPV  : total number of subdomains for each PV level of each field
!     IAFPS  : total number of subdomains for each eta level of each field

!     IOFP2F : total number of 2D fields
!     IOFP2A : total number of subdomains for each 2D field

!     ICPFP : field pointers in P levels
!     ICHFP : field pointers in H levels
!     ICTFP : field pointers in THETA levels
!     ICVFP : field pointers in PV levels
!     ICSFP : field pointers in eta levels

!     IPFP : P level pointers for each field
!     IHFP : H level pointers for each field
!     ITFP : THETA level pointers for each field
!     IVFP : PV level pointers for each field
!     ISFP : eta level pointers for each field

!     IIPFP : subdomain index for each P level of each field
!     IIHFP : subdomain index for each H level of each field
!     IITFP : subdomain index for each THETA level of each field
!     IIVFP : subdomain index for each PV level of each field
!     IISFP : subdomain index for each eta level of each field

!     IC2FP : 2-D field pointers
!     II2FP : subdomain index for each 2D field

INTEGER_M :: IOFPP(NFP3DFP), IOFPH(NFP3DFH), IOFPTH(NFP3DFT),&
        &IOFPPV(NFP3DFV), IOFPS(NFP3DFS)
INTEGER_M :: IAFPP(NFP3P,NFP3DFP), IAFPH(NFP3H,NFP3DFH),&
        &IAFPT(NFP3TH,NFP3DFT) ,IAFPV(NFP3PV,NFP3DFV),&
        &IAFPS(NFP3S,NFP3DFS)
INTEGER_M :: ICPFP(NFP3DFP),ICHFP(NFP3DFH),ICTFP(NFP3DFT)
INTEGER_M :: ICVFP(NFP3DFV),ICSFP(NFP3DFS)
INTEGER_M :: IIPFP(NFPDOM,NFP3P,NFP3DFP), IIHFP(NFPDOM,NFP3H,NFP3DFH),&
        &IITFP(NFPDOM,NFP3TH,NFP3DFT),IIVFP(NFPDOM,NFP3PV,NFP3DFV),&
        &IISFP(NFPDOM,NFP3S,NFP3DFS)
INTEGER_M :: IPFP(NFP3P,NFP3DFP),IHFP(NFP3H,NFP3DFH)
INTEGER_M :: ITFP(NFP3TH,NFP3DFT)
INTEGER_M :: ISFP(NFP3S,NFP3DFS),IVFP(NFP3PV,NFP3DFV)

INTEGER_M :: IOFP2A(NFP2DF), IC2FP(NFP2DF), II2FP(NFPDOM,NFP2DF)

INTEGER_M :: JVAR

!     ==== DUMMY FOR YOMVPOS ===

!     ZFPLEV    : values of post-processing levels

REAL_B :: ZFPLEV(KFPXLEV)

!     ===== DUMMY FOR YOMFP4 ===

!     IGT1FP : number of fields in GT1 (fields to be fited)
!     IAUXFPB: number of fields in GAUXBUF (fields to remain unfited)
!     ISPAFP : number of useful fields in SPAFP
!     ISPBFP : number of useful fields in SPBFP
!     ISPDFP : number of useful fields in SPDFP
!     IGT0FPB: number of fields in GT0BUF during an horizontal pp. time step
!     IDYNFPB: number of fields in GDFPBUF
!     ILEIFP : number of fields in the working arrays for the inverse
!          Legendre transforms.
!     ILEDFP : number of fields in the working arrays for the direct
!          Legendre transforms.

!     ===== OTHER LOCAL VARIABLES =====

CHARACTER*1 CLVFP,CLHFP,CLLFP,CLWFP, CL
CHARACTER*120 CLYFILE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUXFPB,IDYNFPB,IEN,IFPLEV,IGT0FPB,IGT1FP,ILEDFP,ILEIFP,&
 &IOFP2F,ISPAFP,ISPBFP,ISPDFP,IST,ITFPP,ITFPH,ITFPPV,ITFPS,ITFPTH,JSCAN, J

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNOPPFIL


! -------------------------------------------------------------------------

!*       1.  Setup the list of primitive variables for the post-processing

IF (LECMWF) THEN
! use Ln(Ps) as the control variable
  TFP_LNSP%ILMOD=1 ; TFP_DYNDS(TFP_LNSP%ICOD)%ILMOD=1
ELSE
! use Ps as the control variable ; to be replaced later by Ln(Ps)
  TFP_SP%ILMOD=1 ; TFP_DYNDS(TFP_SP%ICOD)%ILMOD=1
ENDIF
! Surface geopotential
TFP_FIS%ILMOD=1 ; TFP_DYNDS(TFP_FIS%ICOD)%ILMOD=1
! U & V
TFP_U%ILMOD=NFLEVG ; TFP_DYNDS(TFP_U%ICOD)%ILMOD=NFLEVG
TFP_V%ILMOD=NFLEVG ; TFP_DYNDS(TFP_V%ICOD)%ILMOD=NFLEVG
! T
TFP_T%ILMOD=NFLEVG ; TFP_DYNDS(TFP_T%ICOD)%ILMOD=NFLEVG
! Q
IF (LFPHUM) THEN
  TFP_Q%ILMOD=NFLEVG ; TFP_DYNDS(TFP_Q%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPWAT) THEN
! Liquid water
  TFP_W%ILMOD=NFLEVG ; TFP_DYNDS(TFP_W%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPICE) THEN
! Ice
  TFP_S%ILMOD=NFLEVG ; TFP_DYNDS(TFP_S%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPCFR) THEN
! Cloud fraction
  TFP_CLF%ILMOD=NFLEVG ; TFP_DYNDS(TFP_CLF%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPO3) THEN
! Ozone ratio
  TFP_O3MX%ILMOD=NFLEVG ; TFP_DYNDS(TFP_O3MX%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPNHPD) THEN
! NH Pressure departure
  TFP_PD%ILMOD=NFLEVG ; TFP_DYNDS(TFP_PD%ICOD)%ILMOD=NFLEVG
ENDIF
IF (LFPNHVD.OR.LFPNHVW) THEN
! True vertical velocity ON UPPER HALF LEVELS +  True vertical velocity ON SURFACE
  TFP_VW%ILMOD=NFLEVG ; TFP_DYNDS(TFP_VW%ICOD)%ILMOD=NFLEVG
  TFP_WWS%ILMOD=1 ; TFP_DYNDS(TFP_WWS%ICOD)%ILMOD=1
ENDIF
DO JVAR=1,NFPASS
  TFP_SCVA(JVAR)%ILMOD=NFLEVG ; TFP_DYNDS(TFP_SCVA(JVAR)%ICOD)%ILMOD=NFLEVG
ENDDO

!*       2.  Pre-initialize the list of the fields to post-process

LLNOPPFIL=.TRUE.
CALL SUFPDYN(ITFPP,ITFPH,ITFPTH,ITFPPV,ITFPS,IOFP2F,&
             &IOFPP,IOFPH,IOFPTH,IOFPPV,IOFPS,&
             &IAFPP,IAFPH,IAFPT,IAFPV,IAFPS,IOFP2A,&
             &ICPFP,ICHFP,ICTFP,ICVFP,ICSFP,IC2FP,&
             &IPFP,IHFP,ITFP,IVFP,ISFP,&
             &IIPFP,IIHFP,IITFP,IIVFP,IISFP,II2FP,&
             &LLNOPPFIL,CLYFILE)

!*       3.  Find maximum dimensions for the working arrays

KFPGT1 =0
KFPAUXB=0
KFPSPA =0
KFPSPD =0
KFPSPB =0
KFPGT0B=0
KFPDYNB=0
KFPLEI =0
KFPLED =0
KAFPOS =0

CALL ALLOCATE_FULLPOS_REQUEST(QFPTYPE,NFPDOM,KFPXLEV,JPOSDYN)  

IF (NFPCT0 >= 0) THEN
  IST=1
  IEN=5
ELSE
  IST=0
  IEN=0
ENDIF

JSCAN=IEN
DO WHILE (JSCAN >= IST)
  CALL SUFPCONF(JSCAN,CLVFP,CLHFP,CLLFP,CLWFP,CFPFMT)
  IF (CLLFP == '0') THEN
    CL=CLVFP
  ELSE
    CL=CLLFP
  ENDIF
  CALL UPDVPOS(CL,&
   &ITFPP,ITFPH,ITFPTH,ITFPPV,ITFPS,IOFP2F,&
   &IOFPP,IOFPH,IOFPTH,IOFPPV,IOFPS,&
   &IAFPP,IAFPH,IAFPT,IAFPV,IAFPS,IOFP2A,&
   &ICPFP,ICHFP,ICTFP,ICVFP,ICSFP,IC2FP,&
   &IPFP,IHFP,ITFP,IVFP,ISFP,&
   &IIPFP,IIHFP,IITFP,IIVFP,IISFP,II2FP,&
   &ZFPLEV,IFPLEV)

  IAUXFPB = 0
  IGT1FP  = 0
  ISPAFP  = 0
  ISPDFP  = 0
  ISPBFP  = 0
  ILEDFP  = 0
  ILEIFP  = 0
  DO J=1,JPOSDYN
    IAUXFPB = IAUXFPB + (1-QFPTYPE%IFIT(J))*QFPTYPE%ILEV(J)
    IGT1FP  = IGT1FP  + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%ISKP(J)
    ISPAFP  = ISPAFP  + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*(1-QFPTYPE%IDIL(J))
    ISPDFP  = ISPDFP  + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%IDIL(J)
    ISPBFP  = ISPBFP  + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%IDIL(J)*NFPDOM
!   later : 
!   DO  JLEV=1, QFPTYPE%ILEV(J)
!     ISPBFP  = ISPBFP  + QFPTYPE%IFIT(J)*QFPTYPE%IDIL(J)*QFPTYPE%IDOM(JLEV,J)
!   ENDDO
    ILEDFP  = ILEDFP  + 2*QFPTYPE%ILED(J)*QFPTYPE%ILEV(J)
    ILEIFP  = ILEIFP  + 2*QFPTYPE%ILEI(J)*QFPTYPE%ILEV(J) + 2*QFPTYPE%IFIT(J)*&
     &QFPTYPE%ILEV(J)*((1-QFPTYPE%IDIL(J))+(QFPTYPE%IDIL(J)*NFPDOM))
!   later : 
!   DO  JLEV=1, QFPTYPE%ILEV(J)
!     ILEIFP  = ILEIFP  + 2*QFPTYPE%ILEI(J) + 2*QFPTYPE%IFIT(J)*&
!      &((1-QFPTYPE%IDIL(J))+(QFPTYPE%IDIL(J)*QFPTYPE%IDOM(JLEV,J)))
!   ENDDO
  ENDDO
  IGT0FPB = ISPAFP + ISPBFP
  IDYNFPB = ISPAFP + ISPDFP + IAUXFPB

  KFPGT1 =MAX(KFPGT1 ,IGT1FP)
  KFPAUXB=MAX(KFPAUXB,IAUXFPB)
  KFPSPA =MAX(KFPSPA ,ISPAFP)
  KFPSPD =MAX(KFPSPD ,ISPDFP)
  KFPSPB =MAX(KFPSPB ,ISPBFP)
  KFPGT0B=MAX(KFPGT0B,IGT0FPB)
  KFPDYNB=MAX(KFPDYNB,IDYNFPB)
  IF (CLVFP == 'M') THEN
    KAFPOS =MAX(KAFPOS,IDYNFPB)
  ENDIF
  KFPLEI =MAX(KFPLEI ,ILEIFP)
  KFPLED =MAX(KFPLED ,ILEDFP)

  IF (IDYNFPB > 0.AND.CLLFP /= '0') THEN
!   There are height or eta levels pp. => add preliminary scan
    IST=0
  ENDIF

  JSCAN=JSCAN-1
ENDDO

CALL DEALLOCATE_FULLPOS_REQUEST(QFPTYPE)

RETURN
END SUBROUTINE SUFPDIM
