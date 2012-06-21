      SUBROUTINE SUSPEC(LDFIRST,KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,
     & PSPW,PSPS,PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,PSPUB,PSPVB,LDINOR,
     & LDSPOR)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LARPEGEF ,LRETC    ,LMESSP   ,
     &            LNHDYN,   N3DINI
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,
     &            SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,
     &            SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,
     &            SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSPEC2   ,LSPQ     ,
     &            LSPO3    ,LSPL     ,LSPI     

#ifdef DOC

!**** *SUSPEC*  - Routine to initialize the spectral fields of the model.

!     Purpose.
!     --------
!           Initialize the spectral fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUSPEC(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF file is read
!               KFILE = 3 the CFNBS file is read (bias, for recursive dfi)
!               KFILE = 5 the CFNPL  file is read
!               PSPVOR etc. - spectral fields
!               LDINOR - switch for initializing the orography
!               LDSPOR - switch indicating whether spectral orography
!                        field has been read

!        Implicit arguments :
!        --------------------
!        The spectral fields of the model.
!        The boundary condition fields of the model.

!     Method.
!     -------
!        See documentation

!     Externals.  SUSPECB - initialize 2D model
!     ----------  SUSPECASM - initialize from ARPEGE file (Shared Memory)
!                 SUSPECADM - initialize from ARPEGE file (Distributed Memory)
!                 SUSPECG - initilaize from GRIB file
!                 SUOROG  - initialize gridpoint orography
!                 SUSPECTC- initialize transmis.coef.for simpl.rad.scheme

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-14
!        Modification : 90-08  (Yves Bouteloup *EERM/CRMD*)
!                       use of *FA* file
!      Modified 91-02-28 by Michel Deque (Relaxation of deep soil values)
!        Christain Blondin : 90-12-25 : PHYSICS field initialization
!        Bill Heckley      : 90-09-06 : option to read from any of the
!                                       spectral files, depending on the
!                                       argument KFILE
!        Modified 91-09-25 by A.Lasserre-Bigorry and M. Deque (scalar variables)
!        modified by M. Deque 91-10-01 (polar values for VCLIP;
!                            default values for VCLIN, VARSF(6) and VARSF(7)
!        Modified 91-11-25 by M.Hamrud (split into SUSPEC and SUGRIDF)
!        Modified 92-02-12 by R. El Khatib (Check file *FA* with namelist)
!        Modified 92-09-15 by F. Taillefer (Start with climatologic file).
!        Modified 93-04-13 by L. Labbe (Initialize grid-point orography for
!                                       2D models)
!        Modified 93-05-15 by M. Hamrud (Initialize from GRIB file)
!        Modified 93-08-24 by D. Giard (KFILE=3)
!        Modified 93-08-24 by R. El Khatib (KFILE=5)
!        Modified 95-06-06 by L. Isaksen (Reordering of spectral arrays)
!        Modified 95-10-01 by M.Hamrud (F90 style passing of args.)
!        Modified 95-12-12 by M.Hamrud (Initialize NFLEVL+1 -NFLSUR)
!        Modified 96-03-01 by P.Courtier (Bugfix i s.w.)
!        Modified 97-09-18 by G.Mozdzynski Support artificial data (N3DINI=1)
!        Modified 96-11-25 by M.Janiskova (Initialize transmission coef.
!                                          for simplified radiation scheme
!        Modified 98-02-11 by R. El Khatib (Move SUEOROG inside SUOROG)
!        Modified 98-04-01 by R. El Khatib (remove LELAM)
!        Modified 97-11-28 by E. Holm (Ozone included)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      REAL PSPVOR(:,:),PSPDIV(:,:)
      REAL PSPT  (:,:),PSPQ  (:,:)
      REAL PSPO3 (:,:),PSPW  (:,:)
      REAL PSPS  (:,:),PSPSPD(:,:)
      REAL PSPSVD(:,:)
      REAL PSPSV (:,:,:)
      REAL PSPSP (:),PSPOR(:)
      REAL PSPUB (:),PSPVB(:)

! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "suspecb.h"
#include "suspecasm.h"
#include "suspecadm.h"
#include "suspecg.h"
#include "suspecg1.h"
      END INTERFACE

!      -----------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS FOR BAROTROPIC MODELS.
!              -------------------------------------------------

      IF(NCONF.EQ.201.OR.NCONF.EQ.121.OR.NCONF.EQ.321.OR.
     &   NCONF.EQ.421.OR.NCONF.EQ.521.OR.NCONF.EQ.621.OR.
     &   NCONF.EQ.202.OR.NCONF.EQ.122.OR.NCONF.EQ.322.OR.
     &   NCONF.EQ.422.OR.NCONF.EQ.522.OR.NCONF.EQ.622.OR.
     &   NCONF.EQ.203.OR.NCONF.EQ.123.OR.NCONF.EQ.323.OR.
     &   NCONF.EQ.423.OR.NCONF.EQ.523.OR.NCONF.EQ.623.OR.
     &   NCONF.EQ.821                                    )THEN

        CALL SUSPECB(KFILE,PSPVOR,PSPDIV,PSPSP,PSPOR)
        LDSPOR=.TRUE.

!      -----------------------------------------------------------


!*       2.    INITIALIZE SPECTRAL FIELDS (3D)
!              -------------------------------

      ELSEIF(NCONF.EQ.1  .OR.NCONF.EQ.101.OR.NCONF.EQ.151
     &   .OR.NCONF.EQ.301.OR.NCONF.EQ.351.OR.NCONF.EQ.401
     &   .OR.NCONF.EQ.501.OR.NCONF.EQ.601.OR.NCONF.EQ.701
     &   .OR.NCONF.EQ.131.OR.NCONF.EQ.801) THEN

        IF (LARPEGEF) THEN

!*       2.1   INITIALIZE SPECTRAL FIELDS FROM *FA* FILE.

          IF (LMESSP) THEN
            CALL SUSPECADM(KFILE,LDFIRST,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,
     &       PSPS,PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,PSPUB,PSPVB,LDINOR)
          ELSE
            CALL SUSPECASM(KFILE,LDFIRST,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,
     &       PSPS,PSPSV,PSPSP,PSPOR,PSPSPD,PSPSVD,PSPUB,PSPVB,LDINOR)
          ENDIF
          LDSPOR=.TRUE.

        ELSE

!*       2.2   INITIALIZE SPECTRAL FIELDS FROM GRIB FILES OR
!              ARTIFICIAL DATA

          IF( N3DINI.EQ.0 )THEN
            CALL SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,PSPS,
     &       PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,LDINOR,LDSPOR)
          ELSE
            CALL SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,
     &       PSPSP,PSPOR,LDINOR,LDSPOR)
          ENDIF
        ENDIF

!*       2.3   INITIALIZE OVERDIMENSIONED SPECTRAL FIELDS

        DO JLEV=NFLEVL+1,NFLSUR
          DO JSP=1,NSPEC2
            PSPVOR(JLEV,JSP) = 0.0
            PSPDIV(JLEV,JSP) = 0.0
            PSPT  (JLEV,JSP) = 0.0
            IF(LSPQ) THEN
              PSPQ  (JLEV,JSP) = 0.0
            ENDIF  
            IF(LSPO3) THEN
              PSPO3 (JLEV,JSP) = 0.0
            ENDIF  
            IF(LSPL) THEN
              PSPW  (JLEV,JSP) = 0.0
            ENDIF  
            IF(LSPI) THEN
              PSPS  (JLEV,JSP) = 0.0
            ENDIF 
            IF(LNHDYN) THEN
              PSPSPD(JLEV,JSP) = 0.0
              PSPSVD(JLEV,JSP) = 0.0
            ENDIF
          ENDDO
        ENDDO     
      ENDIF

!*       2.3  INITIALIZE TRANSMISSION COEFFICIENTS FOR SIMPLIFIED
!             RADIATION SCHEME

      IF (LRETC) THEN
        CALL SUSPECTC(SPRAB3C,SPRAB4C,SPRAB6C,
     &   SPRAB3N,SPRAB4N,SPRAB6N,
     &   SPRAT1C,SPRAT2C,SPRAT3C,SPRAT4C,SPRAT5C,
     &   SPRAT1N,SPRAT2N,SPRAT3N,SPRAT4N,SPRAT5N,
     &   SPCOR,SPAC)
      ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE GRIDPOINT OROGRAPHY.
!              -------------------------------


!*       3.1   INITIALIZE GRIDPOINT OROGRAPHY

      IF(LECMWF) THEN
        IF(LDINOR.AND.LDSPOR) THEN
          WRITE(NULOUT,
     &     '(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
          CALL SUOROG(PSPOR,.FALSE.)
        ENDIF
      ELSE
        IF(LDINOR) THEN
          WRITE(NULOUT,
     &     '(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
          CALL SUOROG(PSPOR,.FALSE.)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSPEC
