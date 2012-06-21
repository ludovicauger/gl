SUBROUTINE SUVPOS(CDCONF,PPLEV,KPPLEV,KI2FLD,KN2FLD,KI3FLD,KN3FLD,KINDLEV,&
 &KLEVS,PLEV,KFPLEV,KSDO3,KSDO2,KSDP3,KSDP2,LDFIT3,LDFIT2,LDDIL,LDSURF)


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFPXLEV
USE YOMAFN   , ONLY : TFP_DYNDS,TFP_U    ,TFP_V    ,TFP_PSI  ,TFP_KHI  ,&
           &TFP_ABS  ,TFP_VOR  ,TFP_DIV  ,TFP_TN   ,TFP_TX
USE YOMFPC   , ONLY : NFPDOM   ,LFPUVDZ  ,LFPUVKP  ,CFPFMT
USE YOMVPOS  , ONLY : QFPTYPE

#ifdef DOC

!**** *SUVPOS*  - INITIALIZE COMMON YOMVPOS

!     PURPOSE.
!     --------
!        Initialize common YOMVPOS which contains control variables
!        for vertical/horizontal post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *SUVPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work
!        PPLEV  : values of post-processing levels
!        KPPLEV : number of post-processing levels
!        KI2FLD : 2D-field pointers
!        KN2FLD : number of 2D-fields
!        KI3FLD : 3D-field pointers
!        KN3FLD : number of 3D-fields
!        KINDLEV: post-processing level pointers for each field
!        KLEVS  : number of post-processing levels for each field
!        KSDO2  : number of subdomains for each 2D field
!        KSDO3  : number of subdomains for each level of each 3D field
!        KSDP2  : subdomain indexes for each 2D field
!        KSDP3  : subdomain indexes for each level of each 3D field
!        LDFIT3 : .TRUE. if upper air fields to be spectrally fitted
!        LDFIT2 : .TRUE. if surface fields to be spectrally fitted
!        LDDIL  : .TRUE. all fields should be dilated to the max. resol. spec. space
!        LDSURF : .TRUE. to compute surface fields in this scan

!          OUTPUT
!     ==== 3D VARIABLES ===

!     PLEV    : values of post-processing levels
!     KFPLEV  : number of post-processing levels


!        IMPLICIT ARGUMENTS
!        --------------------
!          YOMAFN (input)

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
!    D.Dent       : 99-05-06  support for log surface pressure
!    R. El Khatib : 00-08-18 derived type
!    D. Dent      : 00-04-12  support for computation of Montgomery geopotential
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

CHARACTER(LEN=1), INTENT(IN) :: CDCONF

INTEGER_M, INTENT(IN)  :: KN2FLD, KN3FLD, KPPLEV
INTEGER_M, INTENT(IN)  :: KI3FLD(KN3FLD),KINDLEV(KPPLEV,KN3FLD),KLEVS(KN3FLD)
INTEGER_M, INTENT(IN)  :: KI2FLD(KN2FLD)
INTEGER_M, INTENT(IN)  :: KSDO2(KN2FLD), KSDO3(KPPLEV,KN3FLD)
INTEGER_M, INTENT(IN)  :: KSDP2(NFPDOM,KN2FLD), KSDP3(NFPDOM,KPPLEV,KN3FLD)
REAL_B,    INTENT(IN)  :: PPLEV(KPPLEV)
LOGICAL,   INTENT(IN)  :: LDFIT3, LDFIT2, LDDIL, LDSURF
INTEGER_M, INTENT(OUT) :: KFPLEV
REAL_B,    INTENT(OUT) :: PLEV(NFPXLEV)


INTEGER_M :: JDOM, J, JLEV, ICOD, I, IB, JTEST

LOGICAL :: LLSUPL  ! a supplementary condition
LOGICAL :: LLMODEL ! .T. if post-processing on model grid

!     ------------------------------------------------------------------

!*       1.    PRESET REQUEST
!              --------------

LLMODEL = (CFPFMT == 'MODEL')

QFPTYPE%LL(:)=.FALSE.

!*       2.    SETUP REQUEST
!              -------------

!        2.2 post-processing levels

KFPLEV=KPPLEV
DO JLEV=1,KPPLEV
  PLEV(JLEV)=PPLEV(JLEV)
ENDDO


!*       2.3  Request on 2D fields
!             --------------------

IF (LDSURF) THEN

  DO J=1,KN2FLD
    ICOD=KI2FLD(J)
    QFPTYPE%LLSRF(ICOD)=.TRUE.
!   The next line enable to remove automatically the uncomputable fields
    QFPTYPE%LL(ICOD)=(INDEX(TFP_DYNDS(ICOD)%CLNIL,CDCONF) == 0).OR.LLMODEL
    IF (LDFIT2.AND..NOT.TFP_DYNDS(ICOD)%LLGP) THEN
      QFPTYPE%IFIT(ICOD)=1
    ELSE
      QFPTYPE%IFIT(ICOD)=0
    ENDIF
    IF (LDDIL.OR.(TFP_DYNDS(ICOD)%IORDR > 1)) THEN
      QFPTYPE%IDIL(ICOD)=1
    ELSE
      QFPTYPE%IDIL(ICOD)=0
    ENDIF
    QFPTYPE%ILEV(ICOD)=1
    QFPTYPE%ILVP(1,ICOD)=1
    QFPTYPE%IDOM(1,ICOD)=KSDO2(J)
  ENDDO
  DO J=1,KN2FLD
    ICOD=KI2FLD(J)
    DO JDOM=1,KSDO2(J)
      QFPTYPE%IDMP(JDOM,1,ICOD)=KSDP2(JDOM,J)
    ENDDO
  ENDDO

ENDIF

!*       2.4  Request on 3D fields 
!             --------------------

DO J=1,KN3FLD
  ICOD=KI3FLD(J)
  QFPTYPE%LLSRF(ICOD)=.FALSE.
! The next line enable to remove automatically the uncomputable fields
  QFPTYPE%LL(ICOD)=(INDEX(TFP_DYNDS(ICOD)%CLNIL,CDCONF) == 0)
  IF (LDFIT3.AND..NOT.TFP_DYNDS(ICOD)%LLGP) THEN
    QFPTYPE%IFIT(ICOD)=1
  ELSE
    QFPTYPE%IFIT(ICOD)=0
  ENDIF
  IF (LDDIL.OR.(TFP_DYNDS(ICOD)%IORDR > 1)) THEN
    QFPTYPE%IDIL(ICOD)=1
  ELSE
    QFPTYPE%IDIL(ICOD)=0
  ENDIF
  QFPTYPE%ILEV(ICOD)=KLEVS(J)
ENDDO
DO J=1,KN3FLD
  ICOD=KI3FLD(J)
  DO JLEV=1,QFPTYPE%ILEV(ICOD)
    QFPTYPE%ILVP(JLEV,ICOD)=KINDLEV(JLEV,J)
    QFPTYPE%IDOM(JLEV,ICOD)=KSDO3(JLEV,J)
  ENDDO
ENDDO
DO J=1,KN3FLD
  ICOD=KI3FLD(J)
  DO JLEV=1,KLEVS(J)
    DO JDOM=1,QFPTYPE%IDOM(JLEV,ICOD)
      QFPTYPE%IDMP(JDOM,JLEV,ICOD)=KSDP3(JDOM,JLEV,J)
    ENDDO
  ENDDO
ENDDO

!*       3.    CONTROL REQUESTS
!              ----------------

!        3.1   U & V, Psi & Khi never dilated

QFPTYPE%IDIL(TFP_U%ICOD) = 0
QFPTYPE%IDIL(TFP_V%ICOD) = 0
QFPTYPE%IDIL(TFP_PSI%ICOD) = 0
QFPTYPE%IDIL(TFP_KHI%ICOD) = 0

!        3.2   Add missing requests

DO JTEST=1,4
  IF (JTEST == 1) THEN
    I=TFP_U%ICOD ; IB=TFP_V%ICOD ; LLSUPL=.TRUE.
  ELSEIF (JTEST == 2) THEN
    I=TFP_V%ICOD ; IB=TFP_U%ICOD ; LLSUPL=.TRUE.
  ELSEIF (JTEST == 3) THEN
    I=TFP_PSI%ICOD ; IB=TFP_KHI%ICOD ; LLSUPL=LFPUVKP.AND.LDFIT3
  ELSEIF (JTEST == 4) THEN
    I=TFP_KHI%ICOD ; IB=TFP_PSI%ICOD ; LLSUPL=LFPUVKP.AND.LDFIT3
  ENDIF
  IF (LLSUPL) THEN
    IF (QFPTYPE%LL(I).AND..NOT.QFPTYPE%LL(IB)) THEN
!     Add missing component : 
      QFPTYPE%LL(IB)=.TRUE.
      QFPTYPE%IFIT(IB)=QFPTYPE%IFIT(I)
      QFPTYPE%IDIL(IB)= QFPTYPE%IDIL(I)
      QFPTYPE%ILEV(IB)=QFPTYPE%ILEV(I)
      DO JLEV=1,QFPTYPE%ILEV(I)
        QFPTYPE%ILVP(JLEV,IB)=QFPTYPE%ILVP(JLEV,I)
        QFPTYPE%IDOM(JLEV,IB)=QFPTYPE%IDOM(JLEV,I)
      ENDDO
      DO JLEV=1,QFPTYPE%ILEV(I)
        DO JDOM=1,QFPTYPE%IDOM(JLEV,I)
          QFPTYPE%IDMP(JDOM,JLEV,IB)=QFPTYPE%IDMP(JDOM,JLEV,I)
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDDO

!        3.3   Number of fields needed in each space : 

QFPTYPE%ISKP(:)=1
QFPTYPE%ILED(:)=0
QFPTYPE%ILEI(:)=0

IF (LDFIT3) THEN
  IF (QFPTYPE%LL(TFP_U%ICOD).AND.QFPTYPE%LL(TFP_V%ICOD)) THEN
!   Save space for vor/div computed from wind in spectral space
    QFPTYPE%ILED(TFP_U%ICOD)=1
    QFPTYPE%ILED(TFP_V%ICOD)=1
    QFPTYPE%ILEI(TFP_U%ICOD)=1
    QFPTYPE%ILEI(TFP_V%ICOD)=1
  ENDIF
  IF (LFPUVKP) THEN
!   Save space for Psi/Khi computed from wind in spectral space
    QFPTYPE%ILED(TFP_PSI%ICOD)=1
    QFPTYPE%ILED(TFP_KHI%ICOD)=1
  ENDIF
  IF (LFPUVDZ) THEN
!   Save space for auxilary vor/div in gridpoint space
    QFPTYPE%ISKP(TFP_ABS%ICOD)=2
    QFPTYPE%ISKP(TFP_VOR%ICOD)=2
    QFPTYPE%ISKP(TFP_DIV%ICOD)=2
!   Save space for auxilary vor/div in spectral space
    QFPTYPE%ILED(TFP_ABS%ICOD)=2
    QFPTYPE%ILED(TFP_VOR%ICOD)=2
    QFPTYPE%ILED(TFP_DIV%ICOD)=2
  ENDIF
ENDIF

!        3.4   Special difficulties if spectral outputs : 

IF (LLMODEL.AND.LDFIT3) THEN
  IF (LFPUVDZ.AND.QFPTYPE%LL(TFP_ABS%ICOD)) THEN
!   => needs to add the Coriolis parameter just before writing out to file
!   Better remove it for the time being ... (cf ESPFP)
    QFPTYPE%LL(TFP_ABS%ICOD)=.FALSE.
  ENDIF
  IF (LELAM) THEN
    IF (QFPTYPE%LL(TFP_VOR%ICOD).OR.QFPTYPE%LL(TFP_DIV%ICOD)) THEN
!     => (Vor,Div) will be available as (U,V) out of spectral space
!     so more computation is needed to recover them
!     Better remove them for the time being ... (cf ESPFP)
      QFPTYPE%LL(TFP_VOR%ICOD)=.FALSE.
      QFPTYPE%LL(TFP_DIV%ICOD)=.FALSE.
    ENDIF
  ELSE
    IF (QFPTYPE%LL(TFP_U%ICOD).OR.QFPTYPE%LL(TFP_V%ICOD)) THEN
!     => (U,V) will be available as (Vor,Div) out of spectral space
!     so more computation is needed to recover them
!     Better remove them for the time being ... (cf ESPFP)
      QFPTYPE%LL(TFP_U%ICOD)=.FALSE.
      QFPTYPE%LL(TFP_V%ICOD)=.FALSE.
    ENDIF
  ENDIF
ENDIF

IF (LLMODEL) THEN
! Computation of Extreme temperatures are out of object since Tcls is at disposal.
  QFPTYPE%LL(TFP_TX%ICOD)=.FALSE.
  QFPTYPE%LL(TFP_TN%ICOD)=.FALSE.
ENDIF

!        3.4   Nullify all dimensionning parameters for non-requested fields

DO J=1,JPOSDYN

  IF (.NOT.QFPTYPE%LL(J)) THEN
    QFPTYPE%IFIT(J)=0
    QFPTYPE%IDIL(J)=0
    QFPTYPE%ISKP(J)=0
    QFPTYPE%ILED(J)=0
    QFPTYPE%ILEI(J)=0
    QFPTYPE%ILEV(J)=0
  ENDIF

ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUVPOS
