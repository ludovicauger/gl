SUBROUTINE SUFPDS(KFLD,KLEV,KLVP,KSDO,KSDP,&
                  &CDFIELD,KSTA,KXFLD,KFLDDS,KLEVDS,KSDODS,KSDPDS)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFPXLEV
USE YOMFPC   , ONLY : NFPDOM
USE YOMAFN   , ONLY : C1NAM3   ,C1NAM2

#ifdef DOC

!**** *SUFPDS*  - set up full-pos descriptors for dynamics

!     PURPOSE.
!     --------
!        To initialise the descriptors arrays for dynamics

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPDS*

!        EXPLICIT ARGUMENTS
!        --------------------
!            INPUT :
!        KFLD    : field pointer
!        KLEV    : number of levels
!        KLVP    : level pointer
!        KSDO    : number of subdomains for each level
!        KSDP    : subdomains pointers for each level
!        CDFIELD : field name
!        KSTA    : start pointer in descriptors array
!        KXFLD  : dimension of descriptors array
!            OUTPUT:
!        KFLDDS  : descriptor array : field pointer
!        KLEVDS  : descriptor array : level pointer
!        KSDODS  : descriptor array : number of subdomains
!        KSDPDS  : descriptor array : subdomains pointers

!        IMPLICIT ARGUMENTS
!        --------------------
!           YOMAFN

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLD
INTEGER_M :: KLEV
INTEGER_M :: KSTA
INTEGER_M :: KXFLD



CHARACTER*(*) CDFIELD
INTEGER_M :: KLVP(NFPXLEV), KSDO(NFPXLEV), KSDP(NFPDOM,NFPXLEV)
INTEGER_M :: KFLDDS(KXFLD), KLEVDS(KXFLD)
INTEGER_M :: KSDODS(KXFLD), KSDPDS(NFPDOM,KXFLD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JDOM, JLEV



!*       1. INITIALIZE DESCRIPTORS ARRAYS

IF (LEN(CDFIELD) == 12) THEN
  DO JLEV=1,KLEV
    KFLDDS(KFLD-KSTA+JLEV)=((INDEX(C1NAM3,CDFIELD)-1)/12)+1
    KLEVDS(KFLD-KSTA+JLEV)=KLVP(JLEV)
    KSDODS(KFLD-KSTA+JLEV)=KSDO(JLEV)
  ENDDO
  DO JLEV=1,KLEV
    DO JDOM=1,KSDO(JLEV)
      KSDPDS(JDOM,KFLD-KSTA+JLEV)=KSDP(JDOM,JLEV)
    ENDDO
  ENDDO
ELSE
  KFLDDS(KFLD-KSTA+1)=((INDEX(C1NAM2,CDFIELD)-1)/16)+1
  KLEVDS(KFLD-KSTA+1)=0
  KSDODS(KFLD-KSTA+1)=KSDO(1)
  DO JDOM=1,KSDO(1)
    KSDPDS(JDOM,KFLD-KSTA+1)=KSDP(JDOM,1)
  ENDDO
ENDIF

RETURN
END SUBROUTINE SUFPDS
