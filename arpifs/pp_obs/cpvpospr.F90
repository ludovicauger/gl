SUBROUTINE CPVPOSPR(CDCONF)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMFPC   , ONLY : NFPDOM

#ifdef DOC

!**** *CPVPOSPR*  - COMPUTE FIELD POINTERS FOR VERTICAL POST-PROCESSING

!     PURPOSE.
!     --------
!        Compute the pointers of the post-processing fields so that
!        the fields are stored one after the others in the arrays
!        - GT1 (fitted fields) 
!        - GAUX (not fitted fields).
!        - DYNFP (horizontally post-processed fields).
!        Fields not requested are pointing at adress 0
!         To fit the spectral transforms ordering, fields are ordered in GT1 as follows : 
!          all "U", then all "V", then all scalars

!**   INTERFACE.
!     ----------
!       *CALL* *CPVPOSPR*

!        EXPLICIT ARGUMENTS
!        --------------------
!           INPUT  :
!        CDCONF   : Configuration of work for vertical post-processing

!        IMPLICIT ARGUMENTS
!        -----------------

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
!                   3D fields if LDDER=.TRUE., except wind component and Psi/Khi)
!    R. El Khatib : 97-06-02  3 NH fields
!    R. El Khatib : 98-12-11 Cleanup pp of liquid water
!    D.Dent       : 99-05-06 Support for log surface pressure
!    A.Beljaars   : 00-03-06 Extra field 2 and 3 moved from spectral to gp
!    D. Dent      : 00-04-12 Support for computation of Montgomery geopotential
!    R. El Khatib : 99-12-01 Enable processing of spectral ozone
!    R. El Khatib : 00-09-26 substantial rewrite
!    R. El Khatib : 01-03-28 compute QFPTYPE%IGT1 in the proper order to fit the spectral transforms
!    R. El Khatib : 01-04-04 QFPTYPE%IGT1(0) after inverse spectral transform
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

CHARACTER(LEN=1), INTENT(IN) :: CDCONF

INTEGER_M :: IPTRGPX  ! last pointer for GAUX
INTEGER_M :: IPTRGFP  ! last pointer for DYNFP
INTEGER_M :: J, INC
INTEGER_M :: IDIMSCA1 ! Number of scalar fields for the direct spectral transforms
INTEGER_M :: IDIMVD   ! Number of vorticity/divergence fields for the spectral direct transforms (even number)
INTEGER_M :: IDIMGT1  ! Number of gridpoint fields entering the spectral direct transforms
INTEGER_M :: IDIMSCA0 ! Number of scalar non-dilated fields for the inverse spectral transforms
INTEGER_M :: IDIMGT0  ! Number of fields in GT0
INTEGER_M :: IDIMUV   ! Number of U/V momenta in GT0
INTEGER_M :: IVOR     ! last pointer of vorticity fields in GT1
INTEGER_M :: IDIV     ! last pointer of divergence fields in GT1
INTEGER_M :: ISCA1    ! last pointer of scalar fields in GT1
INTEGER_M :: IUMOM    ! last pointer of U momenta in GT0
INTEGER_M :: IVMOM    ! last pointer of V momenta in GT0
INTEGER_M :: ISCA0    ! last pointer of scalar fields in GT0

!     ------------------------------------------------------------------

!*       1.    COMPUTE POINTERS
!              ----------------

IPTRGPX=1
IPTRGFP=1

IF (CDCONF == 'B' .OR. CDCONF == 'V' .OR. CDCONF == 'T' .OR.&
 & CDCONF == 'H' .OR. CDCONF == 'S') THEN

! Compute pointers for GT1/GT0 & GAUX ; reset pointers for DYNFP
  IDIMSCA1=0
  IDIMGT1=0
  IDIMSCA0=0
  IDIMGT0=0
  DO J=1,JPOSDYN
    IDIMSCA1 = IDIMSCA1 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%ISKP(J)*&
     &MAX(0,(1-ABS(QFPTYPE%ILED(J))))
    IDIMGT1 = IDIMGT1 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*QFPTYPE%ISKP(J)
    INC=1+QFPTYPE%IDIL(J)*(NFPDOM-1)
!   later :
!   INC=0
!   DO  JLEV=1, QFPTYPE%ILEV(J)
!     INC  = INC  + (1+QFPTYPE%IDIL(J)*(QFPTYPE%IDOM(JLEV,J)-1))
!   ENDDO
    IDIMSCA0 = IDIMSCA0 + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*INC*&
     &MIN(1,MAX(QFPTYPE%ILEI(J)+1,0))
    IDIMGT0  = IDIMGT0  + QFPTYPE%IFIT(J)*QFPTYPE%ILEV(J)*INC    
  ENDDO
  IF (MOD(IDIMGT1-IDIMSCA1,2) /= 0) THEN
    CALL ABOR1('CPVPOSPR : INTERNAL ERROR ON IDIMSCA1 => SEE SUVPOS')
  ELSE
    IDIMVD=(IDIMGT1-IDIMSCA1)/2
  ENDIF
  IF (MOD(IDIMGT0-IDIMSCA0,2) /= 0) THEN
    CALL ABOR1('CPVPOSPR : INTERNAL ERROR ON IDIMSCA0 => SEE SUVPOS')
  ELSE
    IDIMUV=(IDIMGT0-IDIMSCA0)/2
  ENDIF
  IVOR=1
  IDIV=IDIMVD+1
  ISCA1=2*IDIMVD+1
  IUMOM=1
  IVMOM=IDIMUV+1
  ISCA0=2*IDIMUV+1
  QFPTYPE%IGT1(:,:)=0
  QFPTYPE%IGPX(:)=0
  QFPTYPE%IGFP(:)=0
  DO J=1,JPOSDYN
    IF (QFPTYPE%LL(J)) THEN
      IF (QFPTYPE%IFIT(J) == 1) THEN
!       Pointers for direct transforms : 
        INC=QFPTYPE%ILEV(J)
        IF (QFPTYPE%ILED(J) == 0) THEN
!         Scalar
          QFPTYPE%IGT1(J,1)=ISCA1
          ISCA1=ISCA1+INC
        ELSEIF(QFPTYPE%ILED(J) == 1) THEN
!         Single "U" => treated at the same time as its counterpart
          CYCLE
        ELSEIF(QFPTYPE%ILED(J) < 0) THEN
!         Single "V" => treat its counterpart as well
          QFPTYPE%IGT1(-QFPTYPE%ILED(J),1)=IVOR
          IVOR=IVOR+INC
          QFPTYPE%IGT1(J,1)=IDIV
          IDIV=IDIV+INC
        ELSEIF((QFPTYPE%ILED(J)==2).OR.(QFPTYPE%ILED(J)==3)) THEN
!         Pair (U,V)
          QFPTYPE%IGT1(J,1)=IVOR
          IVOR=IVOR+INC
          QFPTYPE%IGT1(J,2)=IDIV
          IDIV=IDIV+INC
        ENDIF
!       Pointers after inverse transforms :
        INC=QFPTYPE%ILEV(J)*(1+QFPTYPE%IDIL(J)*(NFPDOM-1))
!       later :
!       INC=0
!       DO  JLEV=1, QFPTYPE%ILEV(J)
!         INC  = INC  + (1+QFPTYPE%IDIL(J)*(QFPTYPE%IDOM(JLEV,J)-1))
!       ENDDO
        IF (QFPTYPE%ILEI(J) >= 0) THEN
!         Scalar
          QFPTYPE%IGT1(J,0)=ISCA0
          ISCA0=ISCA0+INC
        ELSEIF(QFPTYPE%ILEI(J) == -1) THEN
!         Single "U" => treated at the same time as its counterpart
          CYCLE
        ELSEIF(QFPTYPE%ILEI(J) == -2) THEN
!         Single "V" => treat its counterpart as well
          QFPTYPE%IGT1(-QFPTYPE%ILED(J),0)=IUMOM
          IUMOM=IUMOM+INC
          QFPTYPE%IGT1(J,0)=IVMOM
          IVMOM=IVMOM+INC
        ENDIF
      ELSEIF(QFPTYPE%IFIT(J) == 0) THEN 
        QFPTYPE%IGPX(J)=IPTRGPX
        IPTRGPX=IPTRGPX+QFPTYPE%ILEV(J)
      ELSE
        CALL ABOR1('CPVPOSPR : INTERNAL ERROR QFPTYPE%IFIT')
      ENDIF
    ENDIF
  ENDDO

ELSEIF (CDCONF == 'M') THEN

! Compute pointers for GAUX only ; reset pointers for GT1 & DYNFP
  QFPTYPE%IGT1(:,:)=0
  QFPTYPE%IGPX(:)=0
  QFPTYPE%IGFP(:)=0
  DO J=1,JPOSDYN  
    IF (QFPTYPE%LL(J)) THEN
      IF(QFPTYPE%IFIT(J) == 0) THEN 
        QFPTYPE%IGPX(J)=IPTRGPX
        IPTRGPX=IPTRGPX+QFPTYPE%ILEV(J)
      ELSE
        CALL ABOR1('CPVPOSPR : INTERNAL ERROR QFPTYPE%IFIT')
      ENDIF
    ENDIF
  ENDDO

ELSEIF (CDCONF == 'Z' .OR. CDCONF == 'E') THEN

! Compute pointers for DYNFP ; keep pointers for GAUX ; reset pointers for GT1
! => needs consistancy with cpfpds for the time being
  QFPTYPE%IGT1(:,:)=0
  QFPTYPE%IGFP(:)=0
  DO J=1,JPOSDYN  
    IF (QFPTYPE%LL(J)) THEN
      QFPTYPE%IGFP(J)=IPTRGFP
      IPTRGFP=IPTRGFP+QFPTYPE%ILEV(J)
    ENDIF
  ENDDO

ENDIF


!     ------------------------------------------------------------------
RETURN
END SUBROUTINE CPVPOSPR
