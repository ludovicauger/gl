SUBROUTINE FPNILPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LDNIL,&
                    &PAUX,KFLDAUX,CDNAME,KIND)

#include "tsmbkind.h"

USE PTRFPB2  , ONLY : MASDO    ,MADOU    ,MADOV
USE YOMRFPDS , ONLY : MFPANIO  ,MFPDIRO  ,MFPBSRO  ,MFPBAALO ,&
            &MFPIVEGO ,MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,&
            &MFPLAIO  ,MFPZ0HO  ,MFPALSO  ,MFPALVO
USE YOMAFN   , ONLY : CNHV     ,CNIC     ,CNACOT   ,&
            &CNDPAT   ,CNRSMIN  ,CNARG    ,CNSAB    ,CND2     ,&
            &CNIVEG   ,CNLAI    ,CNZ0H    ,CNBSR    ,CNBAAL   ,&
            &CNALS    ,CNALV
USE YOMLUN   , ONLY : NULOUT
USE YOMFPG   , ONLY : LFPOSHOR

#ifdef DOC

!**** *FPNILPHY*  - FULL-POS writer of the non-interpolatable fields

!     PURPOSE.
!     --------
!        To compute the fields that are not directly computable 
!        (ie : an auxilary computation has been necessary or a 
!        straight value is applied, unless abort is required).

!**   INTERFACE.
!     ----------
!       *CALL* *FPNILPHY*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS: number of fields to treat in output row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFLDROW: total number of fields in row.
!         KFPROMA: length of the output row.
!         PAUX   : auxilary fields row
!         KFLDAUX: total number of fields in auxilary fields row
!         CDNAME : name of the fields to treat
!         KIND   : kind of interpolation (0 if "nearest point" => no interpolations)

!        OUTPUT:
!         LDNIL : logical mask : .TRUE. if the non-interpolatable 
!                  field has been computed
!         PROW   : output fields row

!        IMPLICIT ARGUMENTS
!        --------------------
!          See module above

!     METHOD.
!     -------
!          Scan the request ; if it is a non-interpolatable field
!          then fill the row as possible or abort ; set the logical mask
!          to .TRUE. if the field row is filled.

!     EXTERNALS.
!     ----------
!      CVLANISO

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-03 (partially from FPINTPHY)
!      R. El Khatib 99-11-23 Enable extrapolations for ISBA clim. fields
!                            when there have been no interpolations before
!      R. El Khatib 00-04-11 Enable pseudo-interpolations for ISBA clim. fields
!                            (ie: option "nearest point")
!        D. Giard   00-10-25 Two more fields for ISBA
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,   INTENT(IN) :: KFIELDS, KFLDROW, KST, KEND, KFPROMA
INTEGER_M,   INTENT(IN) :: KFLDAUX, KIND
REAL_B,      INTENT(IN) :: PAUX(KFPROMA,KFLDAUX)
CHARACTER, INTENT(IN) :: CDNAME(KFIELDS)*16

LOGICAL, INTENT(OUT) :: LDNIL(KFIELDS)
REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

REAL_B :: ZDUMM(KFPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, JFLD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLALFA, LLCONV, LLGAMA
LOGICAL :: LLPOSHOR ! .TRUE. if there are actual interpolations

!     ------------------------------------------------------------------

!*       1. LOOP ON PHYSICAL FIELDS
!           -----------------------

LLPOSHOR=LFPOSHOR.AND.(KIND /= 0)
IERR=0

LDNIL(:)=.TRUE.
DO JFLD=1,KFIELDS
  IF    (CDNAME(JFLD) == CNHV .AND.LLPOSHOR) THEN
!         Resistance to evapotranspiration 
!         => interpolation without object
    PROW(KST:KEND,JFLD)=_ONE_
  ELSEIF(CDNAME(JFLD) == CNIC .AND.LLPOSHOR) THEN
!         Interception content 
!         => interpolation without object
    PROW(KST:KEND,JFLD)=_ZERO_
  ELSEIF(CDNAME(JFLD) == CNACOT.AND.MFPANIO <= 0) THEN
!         Anisotropy of orography
!         => Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
    IF (MASDO > 0.AND.MADOU > 0.AND.MADOV > 0) THEN
      LLCONV=.FALSE.
      LLGAMA=.TRUE.
      LLALFA=.FALSE.
      CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLGAMA,LLALFA,&
       &PROW(1,JFLD),ZDUMM,PAUX(1,MADOU),PAUX(1,MADOV),&
       &PAUX(1,MASDO))
    ELSE
      CALL ABOR1('FPNILPHY : INTERNAL ERROR MASDO/MADOU/MADOV')
    ENDIF
  ELSEIF(CDNAME(JFLD) == CNDPAT.AND.MFPDIRO <= 0) THEN
!         Direction of orography
!         => Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
    IF (MADOU > 0.AND.MADOV > 0) THEN
      LLCONV=.FALSE.
      LLGAMA=.FALSE.
      LLALFA=.TRUE.
      CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLGAMA,LLALFA,&
       &ZDUMM,PROW(1,JFLD),PAUX(1,MADOU),PAUX(1,MADOV),ZDUMM)
    ELSE
      CALL ABOR1('FPNILPHY : INTERNAL ERROR MADOU/MADOV')
    ENDIF
  ELSEIF(CDNAME(JFLD) == CNIVEG.AND.MFPIVEGO <= 0 .AND.LLPOSHOR) THEN
!         Index of vegetation
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNRSMIN.AND.MFPRSMINO <= 0 .AND.LLPOSHOR) THEN
!         Stomatal minimum resistance
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNARG.AND.MFPARGO <= 0 .AND.LLPOSHOR) THEN
!         Percentage of clay within soil
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNSAB.AND.MFPSABO <= 0 .AND.LLPOSHOR) THEN
!         Percentage of sand within soil
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CND2.AND.MFPD2O <= 0 .AND.LLPOSHOR) THEN
!         Root depth
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNLAI.AND.MFPLAIO <= 0 .AND.LLPOSHOR) THEN
!         Leaf area index
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNBSR.AND.MFPBSRO <= 0 .AND.LLPOSHOR) THEN
!         Roughness length of bare surface, times g
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNBAAL.AND.MFPBAALO <= 0 .AND.LLPOSHOR) THEN
!         Bareground albedo (old)
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNALS.AND.MFPALSO <= 0 .AND.LLPOSHOR) THEN
!         Albedo of bare ground
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNALV.AND.MFPALVO <= 0 .AND.LLPOSHOR) THEN
!         Albedo of vegetation
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSEIF(CDNAME(JFLD) == CNZ0H.AND.MFPZ0HO <= 0 .AND.LLPOSHOR) THEN
!         Roughness length for heat times g
    WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON ISBA FIELD '',&
     &A16)') CDNAME(JFLD)
    IERR=IERR+1
  ELSE
    LDNIL(JFLD)=.FALSE.
  ENDIF
ENDDO

IF (IERR > 0) THEN
  CALL ABOR1('FPNILPHY : ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPNILPHY
