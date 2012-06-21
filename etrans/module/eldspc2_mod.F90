MODULE ELDSPC2_MOD
CONTAINS
SUBROUTINE ELDSPC2(KM,KMLOC,KF_UV,KFLDPTRUV,PFFT,PVODI,PSPMEANU,PSPMEANV)


#include "tsmbkind.h"

USE TPM_DIM

USE EUVTVD_MOD

#ifdef DOC

!**** *ELDSPC2* - Spectral computations in direct Legendre transform

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!       Legendre transform.

!**   Interface.
!     ----------
!        CALL ELDSPC2(...)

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

!     Externals.  EUVTVD - u and v to vorticity divergence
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM,KMLOC,KF_UV


REAL_B, INTENT(INOUT)  :: PFFT(:,:)
REAL_B, INTENT(OUT)    :: PVODI(:,:)
INTEGER_M,OPTIONAL,INTENT(IN)  :: KFLDPTRUV(:)
REAL_B, OPTIONAL, INTENT(OUT)    ::  PSPMEANU(:),PSPMEANV(:)
!     LOCAL INTEGER SCALARS
INTEGER_M :: IUS, IUE, IVS, IVE, IVORS, IVORE, IDIVS, IDIVE


!     ------------------------------------------------------------------



!*       2.   COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!             ----------------------------------------------
IUS = 1
IUE = 2*KF_UV
IVS = 2*KF_UV+1
IVE = 4*KF_UV
IVORS = 1
IVORE = 2*KF_UV
IDIVS = 2*KF_UV+1
IDIVE = 4*KF_UV

CALL EUVTVD(KM,KMLOC,KF_UV,KFLDPTRUV,PFFT(:,IUS:IUE),PFFT(:,IVS:IVE),&
           &PVODI(:,IVORS:IVORE),PVODI(:,IDIVS:IDIVE),PSPMEANU,PSPMEANV)

!     ------------------------------------------------------------------

END SUBROUTINE ELDSPC2
END MODULE ELDSPC2_MOD
