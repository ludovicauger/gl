      SUBROUTINE UPDSPTAD(CDCONF,KM,POA1,POA2)


      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NLED2    ,NLED4    ,
     &            NLED5
      USE YOMSPTT  , ONLY : SPTVOR   ,SPTDIV   ,SPTT     ,SPTSP

#ifdef DOC

!**** *UPDSPTAD* - Update spectral tendencies after direct Legendre transform

!     Purpose.
!     --------
!        To update the spectral tendencies for a fixed zonal wave-number
!        from values in POA1 and POA2.

!**   Interface.
!     ----------
!        CALL UPDSPTAD(CDCONF,KM,POA1,POA2)

!        Explicit arguments :  CDCONF - configuration of work (usually 'T')
!        --------------------  KM - zonal wave-number
!                              POA1 - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              POA2 - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  The spectral arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals.  UPDSPTBAD - basic transfer routine (tendencies)
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. Giard * METEO-FRANCE * , from UPDSPT

!     Modifications.
!     --------------
!        Original : 93-04-05
!        D. Giard : 93-05-24 arrays set to 0.
!        R. El Khatib : fortran 90
!        L. Isaksen : Adapted for Message Passing
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL POA1(NLED4,NLED2),       POA2(NLED4,NLED5)
      CHARACTER*1 CDCONF

      INTERFACE
#include "updsptbad.h"
#include "updsptb1ad.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0.    PREAMBLE
!              --------

      IF (CDCONF.NE.'T') CALL ABOR1(' WRONG CONFIGURATION IN UPDSPTAD')

      POA1(:,:)=0.
      POA2(:,:)=0.


!*       1.    UPDATE FIELDS FROM YOMSPTT
!              --------------------------


!*       1.1      VORTICITY AND DIVERGENCE.

      IVOR1=1
      CALL UPDSPTBAD(KM,NFLEVL,POA2(1,IVOR1),SPTVOR)
      IDIV1=2*NFLEVL+1
      CALL UPDSPTBAD(KM,NFLEVL,POA2(1,IDIV1),SPTDIV)

!*       1.2   SURFACE PRESSURE.

      IPS1=4*NFLEVL+1
      CALL UPDSPTB1AD(KM,POA1(1,IPS1),SPTSP)

!*       1.3   TEMPERATURE.

      IF (NFTHER.GE.1) THEN
        ITHER1=2+4*NFLEVL+1
        CALL UPDSPTBAD(KM,NFLEVL,POA1(1,ITHER1),SPTT)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPTAD
