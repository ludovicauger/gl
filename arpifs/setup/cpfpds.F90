!OCL  SCALAR
SUBROUTINE CPFPDS(KFLDGT1,KLEVGT1,KSDOGT1,KSDPGT1,KFLDAUX,KLEVAUX,&
 &KSDOAUX,KSDPAUX)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMDIM   , ONLY : NFPGT1   ,NFPAUXB
USE YOMFPC   , ONLY : NFPDOM
USE YOMAFN   , ONLY : TFP_DYNDS
USE YOMVPOS  , ONLY : QFPTYPE


#ifdef DOC

!**** *CPFPDS*  - Computes Full Post-Processing descriptors of dynamics

!     PURPOSE.
!     --------
!        To initialise each working array to describe post-processed fields ; 


!**   INTERFACE.
!     ----------
!       *CALL* *CPFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------

!          KFLDGT1: field pointers in (fitted fields)
!          KFLDAUX: field pointers in GAUXBUF
!          KLEVGT1: level pointers in (fitted fields)
!          KLEVAUX: level pointers in GAUXBUF
!          KSDOGT1: number of subdomains for each field in (fitted fields)
!          KSDOAUX: number of subdomains for each field in GAUXBUF
!          KSDPGT1: subdomains indexes for each field in (fitted fields)
!          KSDPAUX: subdomains indexes for each field in GAUXBUF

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
!        ORIGINAL : 95-11-08
!    R. El Khatib : 97-06-02  3 NH fields
!    D.Dent       : 99-05-06  support for log surface pressure
!    R. El Khatib : 00-08-18 derived types
!    D. Dent      : 00-04-12  support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS

INTEGER_M :: KFLDGT1(NFPGT1),KFLDAUX(NFPAUXB)
INTEGER_M :: KLEVGT1(NFPGT1),KLEVAUX(NFPAUXB)
INTEGER_M :: KSDOGT1(NFPGT1),KSDOAUX(NFPAUXB)
INTEGER_M :: KSDPGT1(NFPDOM,NFPGT1),KSDPAUX(NFPDOM,NFPAUXB)
INTEGER_M :: IPTRGT1  ! last pointer for (fitted fields)
INTEGER_M :: IPTR(JPOSDYN)  ! pointer for each field
!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JLEV, JDOM, IST


!*       1. INITIALIZE THE LIST OF FIELDS TO POST-PROCESS

IPTRGT1=1
IPTR(:)=0
DO J=1,JPOSDYN
  IF (QFPTYPE%LL(J)) THEN
    IF (QFPTYPE%IFIT(J) == 1) THEN
      IPTR(J)=IPTRGT1
      IPTRGT1=IPTRGT1+QFPTYPE%ILEV(J)
    ENDIF
  ENDIF
ENDDO
DO J=1, JPOSDYN
  IF (IPTR(J) > 0) THEN
!   Fitted field
    IST=IPTR(J)-1
    DO JLEV=1,QFPTYPE%ILEV(J)
      KFLDGT1(IST+JLEV)=TFP_DYNDS(J)%ICOD
      KLEVGT1(IST+JLEV)=QFPTYPE%ILVP(JLEV,J)
      KSDOGT1(IST+JLEV)=QFPTYPE%IDOM(JLEV,J)
    ENDDO
    DO JLEV=1,QFPTYPE%ILEV(J)
      DO JDOM=1,QFPTYPE%IDOM(JLEV,J)
        KFLDGT1(IST+JLEV)=TFP_DYNDS(J)%ICOD
        KLEVGT1(IST+JLEV)=QFPTYPE%ILVP(JLEV,J)
        KSDPGT1(JDOM,IST+JLEV)=QFPTYPE%IDMP(JDOM,JLEV,J)
      ENDDO
    ENDDO
  ELSEIF (QFPTYPE%IGFP(J) > 0 ) THEN
!   Gridpoint field after horizontal interpolations
! (not quite proper but it works)
    IST=QFPTYPE%IGFP(J)-1
    DO JLEV=1,QFPTYPE%ILEV(J)
      KFLDAUX(IST+JLEV)=TFP_DYNDS(J)%ICOD
      KLEVAUX(IST+JLEV)=QFPTYPE%ILVP(JLEV,J)
      KSDOAUX(IST+JLEV)=QFPTYPE%IDOM(JLEV,J)
    ENDDO
    DO JLEV=1,QFPTYPE%ILEV(J)
      DO JDOM=1,QFPTYPE%IDOM(JLEV,J)
        KFLDAUX(IST+JLEV)=TFP_DYNDS(J)%ICOD
        KLEVAUX(IST+JLEV)=QFPTYPE%ILVP(JLEV,J)
        KSDPAUX(JDOM,IST+JLEV)=QFPTYPE%IDMP(JDOM,JLEV,J)
      ENDDO
    ENDDO
  ELSEIF (QFPTYPE%IGPX(J) > 0) THEN
!   Gridpoint field after vertical interpolations
    IST=QFPTYPE%IGPX(J)-1
    DO JLEV=1,QFPTYPE%ILEV(J)
      KFLDAUX(IST+JLEV)=TFP_DYNDS(J)%ICOD
      KLEVAUX(IST+JLEV)=QFPTYPE%ILVP(JLEV,J)
      KSDOAUX(IST+JLEV)=QFPTYPE%IDOM(JLEV,J)
    ENDDO
    DO JLEV=1,QFPTYPE%ILEV(J)
      DO JDOM=1,QFPTYPE%IDOM(JLEV,J)
        KFLDAUX(IST+JLEV)=TFP_DYNDS(J)%ICOD
        KLEVAUX(IST+JLEV)=QFPTYPE%ILVP(JLEV,J)
        KSDPAUX(JDOM,IST+JLEV)=QFPTYPE%IDMP(JDOM,JLEV,J)
      ENDDO
    ENDDO
  ENDIF
ENDDO

RETURN
END SUBROUTINE CPFPDS
