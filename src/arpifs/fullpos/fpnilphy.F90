SUBROUTINE FPNILPHY(KFIELDS,KST,KEND,KFPROMA,KFLDAUX,LDINTER,PAUX,PROW,LDNIL)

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
!         KFIELDS: number of fields in row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFPROMA: length of the output row.
!         KFLDAUX: total number of fields in auxilary fields row
!         LDINTER: .TRUE. if horizontal interpolation active

!        INPUT/OUTPUT:
!         PAUX   : auxilary fields row
!         PROW   : output fields row

!        OUTPUT:
!         LDNIL : logical mask : .TRUE. if the non-interpolatable 
!                  field has been computed

!        IMPLICIT ARGUMENTS
!        --------------------
!          See module below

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
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-09-03 (partially from FPINTPHY)

!     MODIFICATIONS.
!     --------------
!      R. El Khatib 01-03-26 Modified test on KIND to prevent abort in Aladin E-zone
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad: 31-01-2007 Cleanings + optional calcul. of PROW,PAUX,LDNIL
!      R. El Khatib 13-Dec-2012 Fix erroneous tests
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PTRFP4   , ONLY : YRQGFP
USE PTRFPB2  , ONLY : MAFPTR
USE YOMRFPDS , ONLY : MOFPTR
USE YOMAFN   , ONLY : GFP_SDOG ,GFP_PADOU,GFP_PADOV,GFP_ACOT ,GFP_ALS  , &
 & GFP_ALV ,GFP_DPAT ,GFP_RSMIN,GFP_ARG  ,GFP_SAB  ,GFP_D2   , &
 & GFP_IVEG,GFP_LAI  ,GFP_Z0H  ,GFP_BSR  ,GFP_BAAL ,GFP_PHYDS
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDAUX 
LOGICAL           ,INTENT(IN)    :: LDINTER 
REAL(KIND=JPRB)   ,INTENT(IN)   , OPTIONAL :: PAUX(KFPROMA,KFLDAUX) 
REAL(KIND=JPRB)   ,INTENT(INOUT), OPTIONAL :: PROW(KFPROMA,KFIELDS) 
LOGICAL           ,INTENT(OUT)  , OPTIONAL :: LDNIL(KFIELDS) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZDUMM(KFPROMA)
REAL(KIND=JPRB) :: ZU(KFPROMA), ZV(KFPROMA), ZSDO(KFPROMA)

INTEGER(KIND=JPIM) :: IERR, JFLD, ICOD, JI
INTEGER(KIND=JPIM) :: IASDO, IADOU, IADOV

LOGICAL :: LLALFA, LLCONV, LLGAMA, LLN, LLR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cvlaniso.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPNILPHY',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. Initializations
!           ---------------

LLN=PRESENT(LDNIL)
LLR=(PRESENT(PROW).AND.PRESENT(PAUX))

IASDO=MAFPTR(GFP_SDOG%ICOD)
IADOU=MAFPTR(GFP_PADOU%ICOD)
IADOV=MAFPTR(GFP_PADOV%ICOD)

!     ------------------------------------------------------------------

!*       2. LOOP ON PHYSICAL FIELDS
!           -----------------------

IERR=0

DO JFLD=1,KFIELDS

  ICOD=YRQGFP%ICOD(JFLD)
  IF (MOFPTR(ICOD) <= 0) THEN

    IF (ICOD == GFP_ACOT%ICOD) THEN    
      ! Anisotropy of orography
      !  => Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
      IF (IASDO > 0.AND.IADOU > 0.AND.IADOV > 0) THEN
        IF (LLR) THEN
          LLCONV=.FALSE.
          LLGAMA=.TRUE.
          LLALFA=.FALSE.
          DO JI=KST,KEND
            ZU(JI)=PAUX(JI,IADOU)
            ZV(JI)=PAUX(JI,IADOV)
            ZSDO(JI)=PAUX(JI,IASDO)
          ENDDO
          CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLGAMA,LLALFA,PROW(1,JFLD), &
           & ZDUMM,ZU,ZV,ZSDO)  
        ENDIF
        IF (LLN) LDNIL(JFLD)=.TRUE.
      ELSE
        CALL ABOR1('FPNILPHY : INTERNAL ERROR IASDO/IADOU/IADOV')
      ENDIF
    ELSEIF(ICOD == GFP_DPAT%ICOD) THEN
      ! Main axis of orography
      !  => Deconvolution of vector (sigma**2)*(1-gamma)/(1+gamma)
      IF (IADOU > 0.AND.IADOV > 0) THEN
        IF (LLR) THEN
          LLCONV=.FALSE.
          LLGAMA=.FALSE.
          LLALFA=.TRUE.
          DO JI=KST,KEND
            ZU(JI)=PAUX(JI,IADOU)
            ZV(JI)=PAUX(JI,IADOV)
          ENDDO
          CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLGAMA,LLALFA,ZDUMM, &
           & PROW(1,JFLD),ZU,ZV,ZDUMM)  
        ENDIF
        IF (LLN) LDNIL(JFLD)=.TRUE.
      ELSE
        CALL ABOR1('FPNILPHY : INTERNAL ERROR IADOU/IADOV')
      ENDIF
    ELSEIF(LDINTER.AND.GFP_PHYDS(ICOD)%INTER > 0) THEN
      IF (ICOD == GFP_IVEG%ICOD  .OR. &
         & ICOD == GFP_RSMIN%ICOD .OR. &
         & ICOD == GFP_ARG%ICOD   .OR. &
         & ICOD == GFP_SAB%ICOD   .OR. &
         & ICOD == GFP_D2%ICOD    .OR. &
         & ICOD == GFP_LAI%ICOD   .OR. &
         & ICOD == GFP_BSR%ICOD   .OR. &
         & ICOD == GFP_BAAL%ICOD  .OR. &
         & ICOD == GFP_ALS%ICOD   .OR. &
         & ICOD == GFP_ALV%ICOD   .OR. &
         & ICOD == GFP_Z0H%ICOD) THEN  
        WRITE(NULOUT,'(''INTERPOLATION NOT ALLOWED ON FIELD '',A16,&
         & ''. TRY AGAIN WITH THE NEW OPTION NFPCLI=2'')') GFP_PHYDS(ICOD)%CLNAME  
        IERR=IERR+1
      ENDIF 
    ENDIF
  ENDIF

ENDDO

IF (IERR > 0) THEN
  CALL ABOR1('FPNILPHY : ABOR1 CALLED (IERR>0)')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPNILPHY',1,ZHOOK_HANDLE)
END SUBROUTINE FPNILPHY
