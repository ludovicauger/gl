MODULE ELDSPC2AD_MOD
CONTAINS
SUBROUTINE ELDSPC2AD(KM,KF_UV,KMLOC,KFLDPTRUV,PFFT,PVODI,PSPMEANU,PSPMEANV)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TPM_DIM

USE EUVTVDAD_MOD

#ifdef DOC

!**** *ELDSPC2AD* - Spectral computations in direct Legendre transform

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!       Legendre transform.

!**   Interface.
!     ----------
!        CALL ELDSPC2AD(...)

!        Explicit arguments :  
!        --------------------  KM - zonal wave-number
!                              PEPSNM - REPSNM for wavenumber
!                              POA1 - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              POA2 - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.  EUVTVDAD - u and v to vorticity divergence
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                            instead of u,v->vor,div
!        MPP Group: 95-10-01 Support for Message Passing version
!        01-08-27 : R. El Khatib Fix for NPROMATR /= 0
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM) :: KM
INTEGER(KIND=JPIM) :: KF_UV
INTEGER(KIND=JPIM) :: KMLOC
REAL(KIND=JPRB), INTENT(INOUT)  :: PFFT(:,:)
REAL(KIND=JPRB), INTENT(IN)     :: PVODI(:,:)
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN)    ::  KFLDPTRUV(:)
REAL(KIND=JPRB), OPTIONAL, INTENT(INOUT)  ::  PSPMEANU(:),PSPMEANV(:)

INTEGER(KIND=JPIM) :: IUS, IUE, IVS, IVE, IVORS, IVORE, IDIVS, IDIVE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.   COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!             ----------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELDSPC2AD_MOD:ELDSPC2AD',0,ZHOOK_HANDLE)
IUS = 1
IUE = 2*KF_UV
IVS = 2*KF_UV+1
IVE = 4*KF_UV
IVORS = 1
IVORE = 2*KF_UV
IDIVS = 2*KF_UV+1
IDIVE = 4*KF_UV

!*       1.1   SET PART OF POA1 CONTAINING U AND V TO 0.

PFFT(:,IUS:IVE) = 0.0_JPRB

CALL EUVTVDAD(KM,KMLOC,KF_UV,KFLDPTRUV,PFFT(:,IUS:IUE),PFFT(:,IVS:IVE),&
 & PVODI(:,IVORS:IVORE),PVODI(:,IDIVS:IDIVE),PSPMEANU,PSPMEANV)  
IF (LHOOK) CALL DR_HOOK('ELDSPC2AD_MOD:ELDSPC2AD',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE ELDSPC2AD
END MODULE ELDSPC2AD_MOD
