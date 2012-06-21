!OCL  SCALAR
SUBROUTINE SUVFPOS(CDCONF,KFLDGT1,KFLDPDG,KSPA,KSPD,KSPB,KFLDGT0,&
                   &KFLDYN,KLEI,KLED,&
                   &KAUX3,KGT03,KFLDFPD,PLEVD,KDOMFPD,&
                   &KINDFPD,KFLDAFP,KFLDDFP,PLEVAFP,PLEVDFP,&
                   &KFLDFPX,PLEVFPX,LDCPDS)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFPASS   ,NFPGT1   ,NFPAUXB  ,NFPSPA   ,&
            &NFPSPD   ,NFPSPB   ,NFPDYNB
USE PARFPOS  , ONLY : JPOSDYN  ,JPOS3P   ,JPOS3H   ,&
            &JPOS3TH  ,JPOS3PV  ,JPOS3S
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,LFPUVDZ  ,LTRACEFP
USE YOM4FPOS , ONLY : NOFPP    ,NOFPH    ,NOFPS    ,NOFPPV   ,&
            &NOFPTH   ,NCPFP    ,NCHFP    ,NCTFP    ,NCVFP    ,&
            &NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,&
            &NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,&
            &NISFP    ,NPFP     ,NHFP     ,NTFP     ,NVFP     ,&
            &NSFP     ,NOFP2A   ,NC2FP    ,NI2FP    ,NOFP2F   ,&
            &NTFPP    ,NTFPH    ,NTFPTH   ,NTFPPV   ,NTFPS
USE YOMVPOS  , ONLY : XFPLEV   ,NXFPLEV   ,QFPTYPE  ,LFIT2    ,LFIT3     ,&
            &LFPSU1   ,LFPSU2   ,LFPSP    ,LFPLNSP  ,NLEVUMOM  ,&
            &NLEVPSI  ,NLEVDIVE ,NLEVABSV ,NLEVVORT ,NLEVSTDF  ,NLEVSHDF
USE YOMAFPDS , ONLY : NAFPOS   ,MFPFIS2  ,MFPUT2   ,MFPVT2   ,MFPTT2   ,&
           &MFPQT2   ,MFPWT2   ,MFPST2   ,MFPSVT2  ,MFPSPT2  ,MFPAPT2  ,&
           &MFPO3T2  ,MFPPDE2  ,MFPWVE2  ,MFPLPT2  ,MFPWWS2
USE YOMAFN   , ONLY : TFP_PSI  ,TFP_DIV  ,TFP_VOR  ,TFP_ABS  ,TFP_SP   ,&
           &TFP_LNSP ,TFP_FIS  ,TFP_U    ,TFP_V    ,TFP_T    ,TFP_Q    ,&
           &TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_O3MX ,TFP_SCVA ,TFP_PD   ,&
           &TFP_VW   ,TFP_WWS  ,TFP_UJET ,TFP_VJET ,TFP_STD  ,TFP_SHD

#ifdef DOC

!**** *SUVFPOS*  - Initialize Full Post-Processing of dynamics

!     PURPOSE.
!     --------
!        To initialise and sort the list of the dynamic fields to post-process  lds
!        for a given level type of post-processing
!        Fields are stored as follows :
!     ---------------------------------------------------------------------
!     |             FITTED FIELDS                      | UNFITTED FIELDS  |
!     ---------------------------------------------------------------------
!     |           3D                 |       2D        |   3D    |   2D   |
!     ---------------------------------------------------------------------
!     |    UNDERIVED    |  DERIVED   |UNDERIVED|DERIVED|        -         |
!     ---------------------------------------------------------------------
!     |LEV1  LEV2  LEVn |LEV1  LEVn  |       -         |LEV1 LEVq|    -   |
!     ---------------------------------------------------------------------
!     |D1 Dn D1 Dq D1 Dr|   ...      |      ...        |  ...    |  ...   |
!     ---------------------------------------------------------------------


!**   INTERFACE.
!     ----------
!       *CALL* *SUVFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        CDCONF   : Configuration for vertical post-processing
!            OUTPUT:
!        KFLDGT1  : number of post-processed fields to be fitted
!        KFLDPDG  : number of post-processed fields to remain unfitted
!        KSPA     : number of underived pp. fields to be fited
!        KSPD     : number of derived pp. fields to be fited, given one subdom.
!        KSPB     : number of derived pp. fields to be fited
!        KFLDGT0  : number of fitted fields to be horizontally post-processed
!        KFLDYN   : number of post-processed dynamic fields.
!        KLEI     : number of fields for the inverse Legendre transforms
!        KLED     : number of fields computed from wind for the dir. Leg. transf
!        KAUX3    : number of  3D post-processed fields to remain unfitted
!        KGT03    : number of  3D post-processed fields to be fitted
!        KFLDFPD  : field pointer in all-fields array
!        KDOMFPD  : number of subdomains for each field in all-fields array
!        KINDFPD  : indexes of subdomains for each field in all-fields array
!        PLEVD    : level value in all-fields array
!        KFLDAFP  : field pointers in SPAFP
!        KFLDDFP  : field pointers in SPDFP
!        PLEVAFP  : level values in SPAFP
!        PLEVDFP  : level values in SPDFP
!        KFLDFPX  : field pointers in GAUXBUF
!        PLEVFPX  : level values in GAUXBUF
!        LDCPDS   : .TRUE. to compute all descriptors

!        IMPLICIT ARGUMENTS
!        --------------------
!           YOM4FPOS YOMVPOS YOMAFN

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
!    R. El Khatib : 98-04-06  Tunable spectral packing + cleanups
!    D.Dent       : 99-05-06  support for log surface pressure    
!    R. El Khatib : 00-07-31  pointers for horizontally interpolated model fields moved from SUAFPDS
!    R. El Khatib : 00-08-18 derived type
!    D. Dent      : 00-04-12  support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAUX3
INTEGER_M :: KFLDGT0
INTEGER_M :: KFLDGT1
INTEGER_M :: KFLDPDG
INTEGER_M :: KFLDYN
INTEGER_M :: KGT03
INTEGER_M :: KLED
INTEGER_M :: KLEI
INTEGER_M :: KSPA
INTEGER_M :: KSPB
INTEGER_M :: KSPD

LOGICAL, INTENT(IN) :: LDCPDS


CHARACTER*1 CDCONF
INTEGER_M :: KFLDFPD(NFPDYNB), KDOMFPD(NFPDYNB)
INTEGER_M :: KINDFPD(NFPDOM,NFPDYNB)
REAL_B :: PLEVD(NFPDYNB), PLEVFPX(NFPAUXB)
INTEGER_M :: KFLDFPX(NFPAUXB)

!     IFLDGT1: field pointers in GT1
!     IFLDAUX: field pointers in GAUXBUF

!     ILEVGT1: level pointers in GT1
!     ILEVAUX: level pointers in GAUXBUF

!     ISDOGT1: number of subdomains for each field in GT1
!     ISDOAUX: number of subdomains for each field in GAUXBUF

INTEGER_M :: IFLDGT1(NFPGT1),IFLDAUX(NFPAUXB)
INTEGER_M :: KFLDAFP(NFPSPA),KFLDDFP(NFPSPD)
INTEGER_M :: ILEVGT1(NFPGT1),ILEVAUX(NFPAUXB)
INTEGER_M :: ISDOGT1(NFPGT1),ISDOAUX(NFPAUXB)
INTEGER_M :: ISDPGT1(NFPDOM,NFPGT1),ISDPAUX(NFPDOM,NFPAUXB)
REAL_B :: PLEVAFP(NFPSPA),PLEVDFP(NFPSPD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISPA2, ISPA3,JDOM, JFLD, J


!*       1. INITIALIZE THE LIST OF FIELDS TO POST-PROCESS

CALL UPDVPOS(CDCONF,&
             &NTFPP,NTFPH,NTFPTH,NTFPPV,NTFPS,NOFP2F,&
             &NOFPP,NOFPH,NOFPTH,NOFPPV,NOFPS,&
             &NAFPP,NAFPH,NAFPT,NAFPV,NAFPS,NOFP2A,&
             &NCPFP,NCHFP,NCTFP,NCVFP,NCSFP,NC2FP,&
             &NPFP,NHFP,NTFP,NVFP,NSFP,&
             &NIPFP,NIHFP,NITFP,NIVFP,NISFP,NI2FP,&
             &XFPLEV,NXFPLEV)


!*       2. COMPUTE DIMENSIONS

KFLDPDG = 0
KFLDGT1 = 0
KSPA    = 0
KSPD    = 0
KSPB    = 0
KLED    = 0
KLEI    = 0
DO J=1,JPOSDYN
  KFLDPDG = KFLDPDG + (1-QFPTYPE%IFIT(J))*QFPTYPE%ILEV(J)
  KFLDGT1 = KFLDGT1 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%ISKP(J)
  KSPA    = KSPA    + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*(1-QFPTYPE%IDIL(J))
  KSPD    = KSPD    + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%IDIL(J)
  KSPB    = KSPB    + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%IDIL(J)*NFPDOM
! later :
! DO  JLEV=1, QFPTYPE%ILEV(J)
!   KSPB  = KSPB  + QFPTYPE%IFIT(J)*QFPTYPE%IDIL(J)*QFPTYPE%IDOM(JLEV,J)
! ENDDO
  KLED  = KLED  + 2*QFPTYPE%ILED(J)*QFPTYPE%ILEV(J)
  KLEI  = KLEI  + 2*QFPTYPE%ILEI(J)*QFPTYPE%ILEV(J) + 2*QFPTYPE%IFIT(J)*&
   &QFPTYPE%ILEV(J)*((1-QFPTYPE%IDIL(J))+(QFPTYPE%IDIL(J)*NFPDOM))
! later :
! DO  JLEV=1, QFPTYPE%ILEV(J)
!   KLEI  = KLEI  + 2*QFPTYPE%ILEI(J) + 2*QFPTYPE%IFIT(J)*&
!    &((1-QFPTYPE%IDIL(J))+(QFPTYPE%IDIL(J)*QFPTYPE%IDOM(JLEV,J)))
! ENDDO
ENDDO
KFLDGT0 = KSPA + KSPB
KFLDYN  = KSPA + KSPD + KFLDPDG 

KAUX3 = 0
KGT03 = 0
DO J=1,JPOSDYN
  IF (.NOT.QFPTYPE%LLSRF(J)) THEN
    KAUX3 = KAUX3 + (1-QFPTYPE%IFIT(J))*QFPTYPE%ILEV(J)
    KGT03 = KGT03 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*&
     &((1-QFPTYPE%IDIL(J))+(QFPTYPE%IDIL(J)*NFPDOM))
!   later :
!   DO  JLEV=1, QFPTYPE%ILEV(J)
!     KGT03 = KGT03 + QFPTYPE%ILEI(J) + QFPTYPE%IFIT(J)*&
!      &((1-QFPTYPE%IDIL(J))+(QFPTYPE%IDIL(J)*QFPTYPE%IDOM(JLEV,J)))
!   ENDDO
  ENDIF
ENDDO

IF (.NOT.LDCPDS) RETURN ! a good reason to think about the unification with sufpdim !

!*       3. ADRESSES

CALL CPVPOSPR(CDCONF)

IF (CDCONF == 'M') THEN

! Surface pressure or its logarithm
  MFPSPT2=QFPTYPE%IGPX(TFP_SP%ICOD)
  MFPLPT2=QFPTYPE%IGPX(TFP_LNSP%ICOD)
! Surface geopotential
  MFPFIS2=QFPTYPE%IGPX(TFP_FIS%ICOD)
! U & V
  MFPUT2=QFPTYPE%IGPX(TFP_U%ICOD)
  MFPVT2=QFPTYPE%IGPX(TFP_V%ICOD)
! T
  MFPTT2=QFPTYPE%IGPX(TFP_T%ICOD)
! Q
  MFPQT2=QFPTYPE%IGPX(TFP_Q%ICOD)
! Liquid water
  MFPWT2=QFPTYPE%IGPX(TFP_W%ICOD)
! Ice
  MFPST2=QFPTYPE%IGPX(TFP_S%ICOD)
! Cloud fraction
  MFPAPT2=QFPTYPE%IGPX(TFP_CLF%ICOD)
! Ozone ratio
  MFPO3T2=QFPTYPE%IGPX(TFP_O3MX%ICOD)
! Passive scalars => pointer on the first one
  IF (NFPASS > 0) THEN
    MFPSVT2 = QFPTYPE%IGPX(TFP_SCVA(1)%ICOD)
  ENDIF
! NH Pressure departure
  MFPPDE2=QFPTYPE%IGPX(TFP_PD%ICOD)
! True vertical velocity ON UPPER HALF LEVELS
  MFPWVE2=QFPTYPE%IGPX(TFP_VW%ICOD)
! True vertical velocity ON SURFACE
  MFPWWS2=QFPTYPE%IGPX(TFP_WWS%ICOD)

  IF(LTRACEFP) THEN
    WRITE(UNIT=NULOUT,FMT='('' COMMON YOMAFPDS'')')
    WRITE(UNIT=NULOUT,FMT='('' MFPUT2 = '',I4,'' MFPVT2 = '',I4,&
        &'' MFPTT2  = '',I4,'' MFPQT2  = '',I4,'' MFPO3T2 = '',I4,&
        &'' MFPWT2  = '',I4,'' MFPST2  = '',I4,'' MFPSVT2 = '',I4,&
        &'' MFPSPT2 = '',I4,'' MFPAPT2 = '',I4,'' MFPPDE2 = '',I4,&
        &'' MFPWVE2 = '',I4,'' MFPFIS2 = '',I4,'' MFPWWS2 = '',I4,&
        &'' MFPLPT2 = '',I4&
        &)') MFPUT2,MFPVT2,MFPTT2,MFPQT2,MFPO3T2,MFPWT2,MFPST2,MFPSVT2,&
        &MFPSPT2,MFPAPT2,MFPPDE2,MFPWVE2,MFPFIS2,MFPWWS2,MFPLPT2
  ENDIF

  IF (KFLDYN > NAFPOS) THEN
    WRITE(UNIT=NULOUT,FMT='(''KFLDYN = '',I4,'' NAFPOS = '',I4)')KFLDYN,NAFPOS
    CALL ABOR1('SUVFPOS : INTERNAL ERROR KFLDYN > NAFPOS')
!   Notice : to be removed very soon (ie when I/O are removed and sufpdim removed consequently)
  ENDIF

ENDIF



!*       4. INITIALIZE DESCRIPTORS FOR EACH WORKING ARRAY


!*       4.1 DESCRIPTORS FOR (FITTED FIELDS) AND (UNFITTED FIELDS)

CALL CPFPDS(IFLDGT1,ILEVGT1,ISDOGT1,ISDPGT1,IFLDAUX,ILEVAUX,ISDOAUX,&
 &ISDPAUX)


!*       4.2 DESCRIPTORS FOR VERTICALLY POST-PROCESSED FIELDS

CALL SUFPFIT(CDCONF,LFIT2,LFIT3)
LFPSU1=QFPTYPE%LL(TFP_UJET%ICOD)
LFPSU2=QFPTYPE%LL(TFP_VJET%ICOD)
LFPSP=QFPTYPE%LL(TFP_SP%ICOD)
LFPLNSP=QFPTYPE%LL(TFP_LNSP%ICOD)
NLEVUMOM=QFPTYPE%ILEV(TFP_U%ICOD)
NLEVPSI=QFPTYPE%ILEV(TFP_PSI%ICOD)
NLEVDIVE=QFPTYPE%ILEV(TFP_DIV%ICOD)
NLEVABSV=QFPTYPE%ILEV(TFP_ABS%ICOD)
NLEVVORT=QFPTYPE%ILEV(TFP_VOR%ICOD)
NLEVSTDF=QFPTYPE%ILEV(TFP_STD%ICOD)
NLEVSHDF=QFPTYPE%ILEV(TFP_SHD%ICOD)

ISPA2=KFLDGT0-KGT03
ISPA3=KSPA-ISPA2

!     3D fitted underived : 
DO JFLD=1,ISPA3
  KFLDAFP(JFLD)=IFLDGT1(JFLD)
  PLEVAFP(JFLD)=XFPLEV(ILEVGT1(JFLD))
ENDDO

!     3D fitted derived : 
DO JFLD=1,KSPD
  KFLDDFP(JFLD)=IFLDGT1(ISPA3+JFLD)
  PLEVDFP(JFLD)=XFPLEV(ILEVGT1(ISPA3+JFLD))
ENDDO

!     2D fitted : 
DO JFLD=ISPA3+1,KSPA
  KFLDAFP(JFLD)=IFLDGT1(KSPD+JFLD)
  PLEVAFP(JFLD)=_ZERO_
ENDDO

!     3D unfitted :
DO JFLD=1,KAUX3
  KFLDFPX(JFLD)=IFLDAUX(JFLD)
  PLEVFPX(JFLD)=XFPLEV(ILEVAUX(JFLD))
ENDDO

!     2D unfitted : 
DO JFLD=KAUX3+1,KFLDPDG
  KFLDFPX(JFLD)=IFLDAUX(JFLD)
  PLEVFPX(JFLD)=_ZERO_
ENDDO


!*       4.3 DESCRIPTORS FOR HORIZONTALLY POST-PROCESSED FIELDS

!     3-D FITTED :
DO JFLD=1,ISPA3+KSPD
  KFLDFPD(JFLD)=IFLDGT1(JFLD)
  PLEVD  (JFLD)=XFPLEV(ILEVGT1(JFLD))
  KDOMFPD(JFLD)=ISDOGT1(JFLD)
ENDDO
DO JFLD=1,ISPA3+KSPD
  DO JDOM=1,ISDOGT1(JFLD)
    KINDFPD(JDOM,JFLD)=ISDPGT1(JDOM,JFLD)
  ENDDO
ENDDO
!     2-D FITTED :
DO JFLD=ISPA3+KSPD+1,KSPA+KSPD
  KFLDFPD(JFLD)=IFLDGT1(JFLD)
  PLEVD  (JFLD)=_ZERO_
  KDOMFPD(JFLD)=ISDOGT1(JFLD)
ENDDO
DO JFLD=ISPA3+KSPD+1,KSPA+KSPD
  DO JDOM=1,ISDOGT1(JFLD)
    KINDFPD(JDOM,JFLD)=ISDPGT1(JDOM,JFLD)
  ENDDO
ENDDO
!     3-D UNFITTED :
DO JFLD=1,KAUX3
  KFLDFPD(KSPA+KSPD+JFLD)=IFLDAUX(JFLD)
  PLEVD  (KSPA+KSPD+JFLD)=XFPLEV(ILEVAUX(JFLD))
  KDOMFPD(KSPA+KSPD+JFLD)=ISDOAUX(JFLD)
ENDDO
DO JFLD=1,KAUX3
  DO JDOM=1,ISDOAUX(JFLD)
    KINDFPD(JDOM,KSPA+KSPD+JFLD)=ISDPAUX(JDOM,JFLD)
  ENDDO
ENDDO
!     2-D UNFITTED :
DO JFLD=KAUX3+1,KFLDPDG
  KFLDFPD(KSPA+KSPD+JFLD)=IFLDAUX(JFLD)
  PLEVD  (KSPA+KSPD+JFLD)=_ZERO_
  KDOMFPD(KSPA+KSPD+JFLD)=ISDOAUX(JFLD)
ENDDO
DO JFLD=KAUX3+1,KFLDPDG
  DO JDOM=1,ISDOAUX(JFLD)
    KINDFPD(JDOM,KSPA+KSPD+JFLD)=ISDPAUX(JDOM,JFLD)
  ENDDO
ENDDO


RETURN
END SUBROUTINE SUVFPOS
