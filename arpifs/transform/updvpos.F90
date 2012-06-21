SUBROUTINE UPDVPOS(CDCONF,&
             &KTFPP,KTFPH,KTFPTH,KTFPPV,KTFPS,KOFP2F,&
             &KOFPP,KOFPH,KOFPTH,KOFPPV,KOFPS,&
             &KAFPP,KAFPH,KAFPT,KAFPV,KAFPS,KOFP2A,&
             &KCPFP,KCHFP,KCTFP,KCVFP,KCSFP,KC2FP,&
             &KPFP,KHFP,KTFP,KVFP,KSFP,&
             &KIPFP,KIHFP,KITFP,KIVFP,KISFP,KI2FP,&
             &PLEV,KFPLEV)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMDIM   , ONLY : NFLEVG   ,NFPXLEV
USE YOMFPC   , ONLY : CFPFMT   ,RFP3P    ,RFP3H    ,RFP3TH   ,&
            &RFP3PV   ,NRFP3S   ,NFPDOM   ,NFP3DF   ,NFP2DF   ,&
            &NFP3DFS  ,NFP3DFP  ,NFP3DFT  ,NFP3DFH  ,NFP3DFV  ,&
            &NFP3P    ,NFP3H    ,NFP3TH   ,NFP3PV   ,NFP3S    ,&
            &LFIT2D   ,LFITP    ,LFITH    ,LFITT    ,LFITV    ,LFITS,&
            &NFPSPLIT ,MFP3DYN  ,NFPTRSPLIT,LFPSPLIT
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_U    ,TFP_V    ,TFP_T    ,TFP_Q    ,TFP_W    ,&
           &TFP_S    ,TFP_CLF  ,TFP_O3MX ,TFP_DYNDS

#ifdef DOC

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
!        CDCONF    : configuration of work                     (input)
!     KTFPP  : total number of fields in P levels
!     KTFPH  : total number of fields in H levels
!     KTFPTH : total number of fields in THETA levels
!     KTFPPV : total number of fields in PV levels
!     KTFPS  : total number of fields in eta levels

!     KOFPP  : total number of P levels for each field
!     KOFPH  : total number of H levels for each field
!     KOFPTH : total number of THETA levels for each field
!     KOFPPV : total number of PV levels for each field
!     KOFPS  : total number of eta levels for each field

!     KAFPP  : total number of subdomains for each P level of each field
!     KAFPH  : total number of subdomains for each H level of each field
!     KAFPT  : total number of subdomains for each THETA level of each field
!     KAFPV  : total number of subdomains for each PV level of each field
!     KAFPS  : total number of subdomains for each eta level of each field

!     KOFP2F : total number of 2D fields
!     KOFP2A : total number of subdomains for each 2D field

!     KCPFP : field pointers in P levels
!     KCHFP : field pointers in H levels
!     KCTFP : field pointers in THETA levels
!     KCVFP : field pointers in PV levels
!     KCSFP : field pointers in eta levels

!     KPFP : P level pointers for each field
!     KHFP : H level pointers for each field
!     KTFP : THETA level pointers for each field
!     KVFP : PV level pointers for each field
!     KSFP : eta level pointers for each field

!     KIPFP : subdomain index for each P level of each field
!     KIHFP : subdomain index for each H level of each field
!     KITFP : subdomain index for each THETA level of each field
!     KIVFP : subdomain index for each PV level of each field
!     KISFP : subdomain index for each eta level of each field

!     KC2FP : 2-D field pointers
!     KI2FP : subdomain index for each 2D field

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!    R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib 98-08-14 Simplify scan controls
!    R. El Khatib : 98-12-11 Clean up pp of liquid water
!    D.Dent       : 99-05-06 support for log surface pressure 
!    R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps)
!    R. El Khatib : 99-11-16 internal control of Ps vs Ln(Ps) through
!                   LECMWF (should be controlled by NLOSP later)
!    R. El Khatib : 00-07-31 CONF(L,Y) renamed in (Z,E)
!    R. El Khatib : 00-08-18 derived type
!    D. Dent      : 00-04-12 Support for computation of Montgomery geopotential
!    R. El Khatib : 01-03-09 configuration for bi-dimensional fields revisited
!    R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFPLEV
INTEGER_M :: KOFP2F
INTEGER_M :: KTFPH
INTEGER_M :: KTFPP
INTEGER_M :: KTFPPV
INTEGER_M :: KTFPS
INTEGER_M :: KTFPTH

CHARACTER*1 CDCONF

INTEGER_M :: KOFPP(NFP3DFP), KOFPH(NFP3DFH), KOFPTH(NFP3DFT),&
        &KOFPPV(NFP3DFV), KOFPS(NFP3DFS)
INTEGER_M :: KAFPP(NFP3P,NFP3DFP), KAFPH(NFP3H,NFP3DFH),&
        &KAFPT(NFP3TH,NFP3DFT) ,KAFPV(NFP3PV,NFP3DFV),&
        &KAFPS(NFP3S,NFP3DFS)
INTEGER_M :: KCPFP(NFP3DFP),KCHFP(NFP3DFH),KCTFP(NFP3DFT)
INTEGER_M :: KCVFP(NFP3DFV),KCSFP(NFP3DFS)
INTEGER_M :: KIPFP(NFPDOM,NFP3P,NFP3DFP), KIHFP(NFPDOM,NFP3H,NFP3DFH),&
        &KITFP(NFPDOM,NFP3TH,NFP3DFT),KIVFP(NFPDOM,NFP3PV,NFP3DFV),&
        &KISFP(NFPDOM,NFP3S,NFP3DFS)
INTEGER_M :: KPFP(NFP3P,NFP3DFP),KHFP(NFP3H,NFP3DFH)
INTEGER_M :: KTFP(NFP3TH,NFP3DFT)
INTEGER_M :: KVFP(NFP3PV,NFP3DFV),KSFP(NFP3S,NFP3DFS)

INTEGER_M :: KOFP2A(NFP2DF), KC2FP(NFP2DF), KI2FP(NFPDOM,NFP2DF)

REAL_B :: PLEV(NFPXLEV)

REAL_B :: ZRFP3S(NFPXLEV)

! LLDIL = .TRUE. if all fields should be dilated to the max. resolution spectral space
LOGICAL :: LLDIL
! LLSURF = .TRUE. to compute surface fields in this configuration
LOGICAL :: LLSURF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILOOPTR, IMAXLOOP, JLEV, I, J

CHARACTER(LEN=1) :: CL2VH ! configuration for surface-independent 2D fields
CHARACTER(LEN=1) :: CL2CP ! configuration for surface-dependent 2D fields

!     ------------------------------------------------------------------

!*       1.    SELECT SCAN FOR SURFACE FIELDS
!              ------------------------------

IF (CFPFMT == 'MODEL') THEN
  IF (NFP3S > 0) THEN
    CL2VH='S'
  ELSEIF(NFP3H > 0) THEN
    CL2VH='H'
  ELSEIF (NFP3P > 0 .OR. (NFP3TH == 0 .AND. NFP3PV == 0) ) THEN
    CL2VH='B'
  ELSEIF(NFP3TH > 0) THEN
    CL2VH='T'
  ELSEIF(NFP3PV > 0) THEN
    CL2VH='V'
  ENDIF
  CL2CP=CL2VH
ELSE
  IF (NFP3P > 0 .OR. (NFP3TH == 0 .AND. NFP3PV == 0) ) THEN
    CL2VH='B'
  ELSEIF(NFP3TH > 0) THEN
    CL2VH='T'
  ELSEIF(NFP3PV > 0) THEN
    CL2VH='V'
  ENDIF
  IF (NFP3H > 0 .OR. NFP3S == 0) THEN
    CL2CP='Z'
  ELSEIF(NFP3S > 0) THEN
    CL2CP='E'
  ENDIF
ENDIF

LLSURF = (CDCONF == CL2VH .OR. CDCONF == CL2CP)


!*       2.    INITIALIZE REQUEST FOR A GIVEN LEVEL TYPE
!              -----------------------------------------

DO JLEV=1,NFP3S
  ZRFP3S(JLEV)=REAL(NRFP3S(JLEV),JPRB)
ENDDO

LLDIL=(CDCONF == 'V')

IF     (CDCONF == 'B') THEN
  CALL SUVPOS(CDCONF,RFP3P,NFP3P,KC2FP,KOFP2F,KCPFP,KTFPP,KPFP,KOFPP,&
   &PLEV,KFPLEV,KAFPP,KOFP2A,KIPFP,KI2FP,LFITP,LFIT2D,LLDIL,LLSURF)
ELSEIF (CDCONF == 'H') THEN
  CALL SUVPOS(CDCONF,RFP3H,NFP3H,KC2FP,KOFP2F,KCHFP,KTFPH,KHFP,KOFPH,&
   &PLEV,KFPLEV,KAFPH,KOFP2A,KIHFP,KI2FP,LFITH,LFIT2D,LLDIL,LLSURF)
ELSEIF (CDCONF == 'Z') THEN
  CALL SUVPOS(CDCONF,RFP3H,NFP3H,KC2FP,KOFP2F,KCHFP,KTFPH,KHFP,KOFPH,&
   &PLEV,KFPLEV,KAFPH,KOFP2A,KIHFP,KI2FP,.FALSE.,.FALSE.,LLDIL,LLSURF)
ELSEIF (CDCONF == 'V') THEN
  CALL SUVPOS(CDCONF,RFP3PV,NFP3PV,KC2FP,KOFP2F,KCVFP,KTFPPV,&
   &KVFP,KOFPPV,&
   &PLEV,KFPLEV,KAFPV,KOFP2A,KIVFP,KI2FP,LFITV,LFIT2D,LLDIL,LLSURF)
ELSEIF (CDCONF == 'T') THEN
  CALL SUVPOS(CDCONF,RFP3TH,NFP3TH,KC2FP,KOFP2F,KCTFP,KTFPTH,&
   &KTFP,KOFPTH,&
   &PLEV,KFPLEV,KAFPT,KOFP2A,KITFP,KI2FP,LFITT,LFIT2D,LLDIL,LLSURF)
ELSEIF (CDCONF == 'E') THEN
  CALL SUVPOS(CDCONF,ZRFP3S,NFP3S,KC2FP,KOFP2F,KCSFP,KTFPS,KSFP,KOFPS,&
   &PLEV,KFPLEV,KAFPS,KOFP2A,KISFP,KI2FP,.FALSE.,.FALSE.,LLDIL,LLSURF)
ELSEIF (CDCONF == 'S') THEN
  CALL SUVPOS(CDCONF,ZRFP3S,NFP3S,KC2FP,KOFP2F,KCSFP,KTFPS,KSFP,KOFPS,&
   &PLEV,KFPLEV,KAFPS,KOFP2A,KISFP,KI2FP,LFITS,LFIT2D,LLDIL,LLSURF)
ELSEIF (CDCONF == 'M') THEN
! This is the internal configuration to select the model
! primitive variables for horizontal interpolations
! Remark : subdomain selection is useless here => set to 1.
  KFPLEV=NFLEVG
  DO JLEV=1,KFPLEV
    PLEV(JLEV)=REAL(JLEV,JPRB)
  ENDDO
  DO J=1, JPOSDYN
    QFPTYPE%LL(J)=(TFP_DYNDS(J)%ILMOD > 0)
    QFPTYPE%LLSRF(J)=(TFP_DYNDS(J)%ILMOD == 1)
    QFPTYPE%IFIT(J)=0
    QFPTYPE%IDIL(J)=0
    QFPTYPE%ILED(J)=0
    QFPTYPE%ILEI(J)=0
    QFPTYPE%ISKP(J)=1
    QFPTYPE%ILEV(J)=TFP_DYNDS(J)%ILMOD
  ENDDO
  DO J=1, JPOSDYN
    DO JLEV=1,QFPTYPE%ILEV(J)
      QFPTYPE%ILVP(JLEV,J)=JLEV
      QFPTYPE%IDOM(JLEV,J)=1
      QFPTYPE%IDMP(1,JLEV,J)=1
    ENDDO
  ENDDO
  IF (LFPSPLIT) THEN
!   Re-selection of the fields :
    QFPTYPE%LL(:)=.FALSE.
    ILOOPTR=NFPTRSPLIT
    IMAXLOOP=NFPTRSPLIT+NFPSPLIT-1
    IF( IMAXLOOP >= MFP3DYN ) THEN
!     Treatment of surface fields
      DO J=1, JPOSDYN
        QFPTYPE%LL(J)=QFPTYPE%LL(J).OR.(TFP_DYNDS(J)%ILMOD == 1)
      ENDDO
    ENDIF
    IF( (ILOOPTR == 1).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_U%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
      I=TFP_V%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF
    IF( (ILOOPTR == 3).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_T%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF
    IF ( (ILOOPTR == 4).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_Q%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF
    IF ( (ILOOPTR == 5).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_W%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF 
    IF ( (ILOOPTR == 6).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_S%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF 
    IF ( (ILOOPTR == 7).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_CLF%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF 
    IF ( (ILOOPTR == 8).AND.(ILOOPTR <= IMAXLOOP) ) THEN
      I=TFP_O3MX%ICOD
      QFPTYPE%LL(I)=QFPTYPE%LL(I).OR.(TFP_DYNDS(I)%ILMOD > 1)
      ILOOPTR=ILOOPTR + 1
    ENDIF
  ENDIF
  DO J=1,JPOSDYN
    IF (.NOT.QFPTYPE%LL(J)) THEN
      QFPTYPE%ISKP(J)=0
      QFPTYPE%ILEV(J)=0
    ENDIF
  ENDDO
ELSE
  CALL ABOR1('UPDVPOS : UNKNOWN CDCONF')
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE UPDVPOS
