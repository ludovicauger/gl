SUBROUTINE SUVFPOS(CDCONF,KGT1,KAUX,KSPD,KSPB,KVDDIR,KSCDIR,KGT0,KGP,&
 &KVDDIRG,KSCDIRG,KVDINV,KSCINV,KVDINVG,KSCINVG)


#include "tsmbkind.h"

USE YOM4FPOS , ONLY : NOFPP    ,NOFPH    ,NOFPS    ,NOFPPV   ,&
            &NOFPTH   ,NCPFP    ,NCHFP    ,NCTFP    ,NCVFP    ,&
            &NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,&
            &NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,&
            &NISFP    ,NPFP     ,NHFP     ,NTFP     ,NVFP     ,&
            &NSFP     ,NOFP2A   ,NC2FP    ,NI2FP    ,NOFP2F   ,&
            &NTFPP    ,NTFPH    ,NTFPTH   ,NTFPPV   ,NTFPS
USE YOMVPOS  , ONLY : XFPLEV   ,NXFPLEV   ,QFPTYPE ,NFPOSDYN ,NFPTRDYN 
USE YOMMP    , ONLY : MYSETV

#ifdef DOC

!**** *SUVFPOS*  - Initialize Full Post-Processing of dynamics

!     PURPOSE.
!     --------
!        To initialise and sort the list of the dynamic fields to post-process  lds
!        for a given level type of post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUVFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        CDCONF: Configuration for vertical post-processing
!            OUTPUT:
!        KGT1  : number of post-processed fields to be fitted
!        KAUX  : number of post-processed fields to remain unfitted
!        KSPD  : number of derived pp. fields to be fited, given one subdom.
!        KSPB  : number of derived pp. fields to be fited
!        KVDDIR: number of vector fields in spectral arrays - direct transforms
!        KSCDIR: number of scalar fields in spectral arrays - direct transforms
!        KGT0  : number of fitted fields to be horizontally post-processed
!        KGP   : number of post-processed dynamic fields.
!        KVDDIRG: global number of vector fields in spectral arrays - direct transforms
!        KSCDIRG: global number of scalar fields in spectral arrays - direct transforms
!        KVDINV: number of vector fields in spectral arrays - inverse transforms
!        KSCINV: number of scalar fields in spectral arrays - inverse transforms
!        KVDINVG: global number of vector fields in spectral arrays - inverse transforms
!        KSCINVG: global number of scalar fields in spectral arrays - inverse transforms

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
!    R. El Khatib : 01-04-05 cleaning on YOMVPOS
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGT0
INTEGER_M :: KGT1
INTEGER_M :: KAUX
INTEGER_M :: KGP
INTEGER_M :: KSPB
INTEGER_M :: KSPD
INTEGER_M :: KVDDIR, KSCDIR, KVDDIRG, KSCDIRG
INTEGER_M :: KVDINV, KSCINV, KVDINVG, KSCINVG

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, IJ, JL, IVSET, ISDIR, ISINV, INC
INTEGER_M :: IMOMDIR, IMOMDIRG, IMOMINV, IMOMINVG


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

!        2.1 Global dimensions

KGP  = 0
KAUX = 0
KGT1 = 0
KGT0 = 0
KSCDIRG=0
IMOMDIRG=0
KSCINVG=0
IMOMINVG=0
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  KGP  = KGP  + QFPTYPE%ILEV(IJ)
  KAUX = KAUX + (1-QFPTYPE%IFIT(IJ))*QFPTYPE%ILEV(IJ)
ENDDO
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  ISDIR=MAX(0,(1-ABS(QFPTYPE%ILED(IJ))))
  ISINV=MIN(1,MAX(QFPTYPE%ILEI(IJ)+1,0))
  IF (QFPTYPE%IFIT(IJ) == 1) THEN
    DO JL=1,QFPTYPE%ILEV(IJ)
      INC = QFPTYPE%ISPD(JL,IJ)
      KGT1 = KGT1 + QFPTYPE%ISKP(IJ)
      KSCDIRG  = KSCDIRG + QFPTYPE%ISKP(IJ)*ISDIR
      IMOMDIRG = IMOMDIRG + QFPTYPE%ISKP(IJ)*(1-ISDIR)
      KGT0 = KGT0 + INC
      KSCINVG  = KSCINVG + INC*ISINV
      IMOMINVG = IMOMINVG + INC*(1-ISINV)
    ENDDO
  ENDIF
ENDDO
IF (MOD(IMOMDIRG,2) /= 0) THEN
  CALL ABOR1('SUVFPOS : INTERNAL ERROR ON DIR VECTOR FIELDS => SEE SUVPOS')
ELSEIF (MOD(IMOMINVG,2) /= 0) THEN
  CALL ABOR1('SUVFPOS : INTERNAL ERROR ON INV VECTOR FIELDS => SEE SUVPOS')
ELSE
  KVDDIRG = IMOMDIRG/2
  KVDINVG = IMOMINVG/2
ENDIF

!        2.1 Local dimensions

KSPD = 0
KSPB = 0
KSCDIR = 0
IMOMDIR = 0
KSCINV=0
IMOMINV=0
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  ISDIR=MAX(0,(1-ABS(QFPTYPE%ILED(IJ))))
  ISINV=MIN(1,MAX(QFPTYPE%ILEI(IJ)+1,0))
  DO JL=1,QFPTYPE%ILEV(IJ)
    INC = QFPTYPE%ISPD(JL,IJ)
    IVSET=QFPTYPE%IFIT(IJ)*MAX(0,(1-ABS((MYSETV-QFPTYPE%ISET(JL,IJ))))) 
    KSPD    = KSPD    + IVSET*QFPTYPE%IDIL(IJ)
    KSCDIR  = KSCDIR  + IVSET*QFPTYPE%ISKP(IJ)*ISDIR
    IMOMDIR = IMOMDIR + IVSET*QFPTYPE%ISKP(IJ)*(1-ISDIR)
    KSPB    = KSPB    + IVSET*INC
    KSCINV  = KSCINV  + IVSET*INC*ISINV
    IMOMINV = IMOMINV + IVSET*INC*(1-ISINV)
  ENDDO
ENDDO
IF (MOD(IMOMDIR,2) /= 0) THEN
  CALL ABOR1 &
   &('SUVFPOS : INTERNAL ERROR ON LOCAL DIR VECTOR FIELDS => SEE SUVPOS')
ELSEIF (MOD(IMOMINV,2) /= 0) THEN
  CALL ABOR1 &
   &('SUVFPOS : INTERNAL ERROR ON LOCAL INV VECTOR FIELDS => SEE SUVPOS')
ELSE
  KVDDIR = IMOMDIR/2
  KVDINV = IMOMINV/2
ENDIF

RETURN
END SUBROUTINE SUVFPOS
