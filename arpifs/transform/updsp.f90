      SUBROUTINE UPDSP(CDCONF,KM,POA1,POA2)

      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NFAUX    ,
     &            NLED2    ,NLED4    ,NLED5
      USE YOMLAP   , ONLY : NASM0
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPSV     ,SPSP
      USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E
      USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *UPDSP* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update the spectral arrays for a fixed zonal wave-number
!        from values in POA1 and POA2.

!**   Interface.
!     ----------
!        CALL UPDSP(CDCONF,KM,POA1,POA2)

!        Explicit arguments :  CDCONF - configuration of work (see man.)
!        --------------------  KM - zonal wave-number
!                              POA1 - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              POA2 - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  The spectral arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals.  UPDSPB - basic transfer routine
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-02
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 94-08-02 R. El Khatib - interface to UPDSPB
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                            instead of u,v->vor,div
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL POA1(NLED4,NLED2),       POA2(NLED4,NLED5)
      CHARACTER*1 CDCONF

      INTERFACE
#include "updspb.h"
#include "updspb1.h"
      END INTERFACE

      LLA=CDCONF.EQ.'A'.OR.CDCONF.EQ.'G'
      LLB=CDCONF.EQ.'B'
      LLC=CDCONF.EQ.'C'

!     ------------------------------------------------------------------

!*       1.    UPDATE FIELDS IN YOMSP
!              -----------------------


!*       1.1      VORTICITY AND DIVERGENCE.

      IF (NFLEVL.GT.0) THEN
        IVOR1=1
        CALL UPDSPB(KM,1,NFLEVL,POA2(1,IVOR1),SPVOR)
        IDIV1=2*NFLEVL+1
        CALL UPDSPB(KM,1,NFLEVL,POA2(1,IDIV1),SPDIV)
        IF (KM.EQ.0) THEN
          SPVOR(:,NASM0(0))=0.
          SPDIV(:,NASM0(0))=0.
        ENDIF
      ENDIF

!*       1.2   SURFACE PRESSURE.

      IF (NPSP.EQ.1) THEN
        IPS1=4*NFLEVL+1
        CALL UPDSPB1(KM,POA1(1,IPS1),SPSP)
      ENDIF

      IF (NFLEVL.GT.0) THEN

!*       1.3   THERMO-DYNAMIC VARIABLES.

        DO JV=1,NFTHER
          ITHER1=2*NPSP+4*NFLEVL+2*NFLEVL*(JV-1)+1
          CALL UPDSPB(KM,1,NFLEVL,POA1(1,ITHER1),SPHV(:,:,JV))
        ENDDO

!*       1.4   PASSIV SCALAR VARIABLES.

        DO JV=1,NFPASS
          IPASS1=2*NPSP+4*NFLEVL+2*NFLEVL*NFTHER+2*NFLEVL*(JV-1)+1
          CALL UPDSPB(KM,1,NFLEVL,POA1(1,IPASS1),SPSV(:,:,JV))
        ENDDO

!*       1.5   AUXILLARY VARIABLES.

        IF(LLA)THEN
          IVARS=NFAUX
        ELSEIF(LLB)THEN
          IVARS=NFPP3E
        ELSEIF(LLC)THEN
          IVARS=NFMP3E
        ELSE
          IVARS=0
          CALL ABOR1(' UPDSP - UNKNOWN CONFIGURATION ')
        ENDIF
        DO JV=1,IVARS
          IAUX1=2*NPSP+4*NFLEVL+2*NFLEVL*(NFTHER+NFPASS)+2*NFLEVL*(JV-1)
     &          +1
          CALL UPDSPB(KM,1,NFLEVL,POA1(1,IAUX1),SPAUX(:,:,JV))
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSP
