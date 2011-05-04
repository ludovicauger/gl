SUBROUTINE EPAK3WSP(PDATA,KDIM,KFIELDS)

!**** EPAK3WSP
!     -------

!     Purpose
!     -------
!       Transfering spectral data variables to GT3SPBUF 
!       for coupling on spectral data


!**   Interface.
!     ----------

!        Explicit arguments :
!        --------------------
!           PDATA  : input data to transfer
!           KDIM   : horizontal dimension of PDATA
!           KFIELDS: number of fields in PDATA

!        Implicit arguments :  Dimensions, scanning parameters
!        --------------------  

!     Method.
!     --------- 

!     Externals.
!     ----------
!               none

!     Reference.
!     ----------
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author.
!     -------
!      01/10/04, R.Radu original

!     Modifications.
!     --------------
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      --------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMDIM   , ONLY : NSPEC2   ,NS3D     ,NFD2D    ,NFLEVL 
USE ELBC0A_MOD,ONLY : LESPCPL
USE ELBC0B_MOD,ONLY : LESPCPL  ,NEDLSTSP ,GT3SPBUF
USE ELBC3_MOD, ONLY : LESWLS

!      --------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KDIM, KFIELDS
REAL(KIND=JPRB),    INTENT(IN) :: PDATA(KDIM,KFIELDS)

!      --------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     IGT3SP  : index of spectral coupling data (for ALL fields)
!     I3SIZE: size of 1 coupling dataset in GT3SPBUF 
!     ISWAP: offset due to coupling data swap 
!                (start address to write data on GT3SPBUF)
INTEGER(KIND=JPIM) :: I3SIZE, IGT3SP, ISTART, ISWAP, JF, JS

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3WSP',0,ZHOOK_HANDLE)
!      --------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

!     1.1 Size of a coupling dataset
!         --------------------------

I3SIZE=NEDLSTSP*(NS3D*NFLEVL+NFD2D)
ISTART=0

!     1.2 Adresses of the coupling datasets + intermediate variables
!         ----------------------------------------------------------

IF (LESWLS) THEN
  ISWAP=ISTART
ELSE
  ISWAP=ISTART+I3SIZE
ENDIF


!     2.     STORE COUPLING DATA
!            -------------------

IF (LESPCPL) THEN
  DO JF=1 ,KFIELDS
    IGT3SP=(JF-1)*NSPEC2
    DO JS=1 ,NSPEC2
      GT3SPBUF(IGT3SP+JS+ISWAP)=PDATA(JS,JF)
    ENDDO
  ENDDO
ENDIF

!      --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EPAK3WSP',1,ZHOOK_HANDLE)
END SUBROUTINE EPAK3WSP
