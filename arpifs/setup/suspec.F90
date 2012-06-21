SUBROUTINE SUSPEC(LDFIRST,KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,&
 &PSPW,PSPS,PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,PSPUB,PSPVB,LDINOR,&
 &LDSPOR)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LARPEGEF ,LRETC    ,&
            &LNHDYN,   N3DINI   ,LRETCFOU, LBLEND
USE YOMCT0B  , ONLY : LECMWF
USE YOMSPTC  , ONLY : SPRAB3C  ,SPRAB4C  ,SPRAB6C  ,SPRAB3N  ,&
            &SPRAB4N  ,SPRAB6N  ,SPRAT1C  ,SPRAT2C  ,SPRAT3C  ,&
            &SPRAT4C  ,SPRAT5C  ,SPRAT1N  ,SPRAT2N  ,SPRAT3N  ,&
            &SPRAT4N  ,SPRAT5N  ,SPCOR    ,SPAC
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSPEC2   ,LSPQ     ,&
            &LSPO3    ,LSPL     ,LSPI     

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
!     ----------  SUSPECADM - initialize from ARPEGE file
!                 SUSPECG - initilaize from GRIB file
!                 SUOROG  - initialize gridpoint orography
!                 SUSPECTC- initialize transmis.coef.for simpl.rad.scheme
!                 SUSPECTCFOU- initialize Fou.transmis.coef.for simpl.rad.scheme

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
!        Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!        Modified 99-04-16 by R. El Khatib suspecasm+dm => suspeca + suspecabld
!        Modified 00-04-18 by M. SZCZECH: spectral thermodynamic ozon
!        Modified 01-04-20 by R. El Khatib : LARPEGEF + N3DINI for tests
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFILE

!     DUMMY LOGICAL SCALARS
LOGICAL LDFIRST
LOGICAL LDINOR
LOGICAL LDSPOR



REAL_B :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B :: PSPT  (:,:),PSPQ  (:,:)
REAL_B :: PSPO3 (:,:),PSPW  (:,:)
REAL_B :: PSPS  (:,:),PSPSPD(:,:)
REAL_B :: PSPSVD(:,:)
REAL_B :: PSPSV (:,:,:)
REAL_B :: PSPSP (:),PSPOR(:)
REAL_B :: PSPUB (:),PSPVB(:)

! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JSP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDATA



INTERFACE
#include "suspecb.h"
#include "suspecg.h"
#include "suspecg1.h"
END INTERFACE

!      -----------------------------------------------------------


!*       1.    INITIALIZE SPECTRAL FIELDS FOR BAROTROPIC MODELS.
!              -------------------------------------------------

IF(NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
   &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
   &NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
   &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622.OR.&
   &NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
   &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623.OR.&
   &NCONF == 821                                    )THEN

  CALL SUSPECB(KFILE,PSPVOR,PSPDIV,PSPSP,PSPOR)
  LDSPOR=.TRUE.

!      -----------------------------------------------------------


!*       2.    INITIALIZE SPECTRAL FIELDS (3D)
!              -------------------------------

ELSEIF(NCONF == 1.OR.NCONF == 101.OR.NCONF == 151 &
   &.OR.NCONF == 301.OR.NCONF == 351.OR.NCONF == 401 &
   &.OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 701 &
   &.OR.NCONF == 131.OR.NCONF == 801) THEN

  IF (LARPEGEF.AND.(N3DINI == 0)) THEN

!*       2.1   INITIALIZE SPECTRAL FIELDS FROM *FA* FILE.

    CALL SUSPECA(KFILE,LLDATA,PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
     &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPO3,PSPUB,PSPVB,LDINOR)
    IF (LBLEND .AND. KFILE == 0) THEN
      CALL SUSPECABLD(PSPVOR,PSPDIV,PSPT,PSPQ,PSPW,PSPS,PSPSV,&
       &PSPSP,PSPOR,PSPSPD,PSPSVD,PSPO3,LDINOR)
    ENDIF
    LDSPOR=.TRUE.

  ELSEIF ( N3DINI == 0 ) THEN

!*       2.2   INITIALIZE SPECTRAL FIELDS FROM GRIB FILES


      CALL SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,PSPS,&
       &PSPSPD,PSPSVD,PSPSV,PSPSP,PSPOR,LDINOR,LDSPOR)

  ELSE

!*       2.2   INITIALIZE SPECTRAL FIELDS FROM ARTIFICIAL DATA

      CALL SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPW,PSPS,&
       &PSPSP,PSPOR,LDINOR,LDSPOR)

  ENDIF

!*       2.3   INITIALIZE OVERDIMENSIONED SPECTRAL FIELDS

  DO JLEV=NFLEVL+1,NFLSUR
    DO JSP=1,NSPEC2
      PSPVOR(JLEV,JSP) = _ZERO_
      PSPDIV(JLEV,JSP) = _ZERO_
      PSPT  (JLEV,JSP) = _ZERO_
      IF(LSPQ) THEN
        PSPQ  (JLEV,JSP) = _ZERO_
      ENDIF
      IF(LSPO3) THEN
        PSPO3 (JLEV,JSP) = _ZERO_
      ENDIF
      IF(LSPL) THEN
        PSPW  (JLEV,JSP) = _ZERO_
      ENDIF
      IF(LSPI) THEN
        PSPS  (JLEV,JSP) = _ZERO_
      ENDIF
      IF(LNHDYN) THEN
        PSPSPD(JLEV,JSP) = _ZERO_
        PSPSVD(JLEV,JSP) = _ZERO_
      ENDIF
    ENDDO
  ENDDO
ENDIF

!*       2.3  INITIALIZE TRANSMISSION COEFFICIENTS FOR SIMPLIFIED
!             RADIATION SCHEME

! * storage in spectral coefficients.
IF (LRETC) THEN
  CALL SUSPECTC(SPRAB3C,SPRAB4C,SPRAB6C,&
   &SPRAB3N,SPRAB4N,SPRAB6N,&
   &SPRAT1C,SPRAT2C,SPRAT3C,SPRAT4C,SPRAT5C,&
   &SPRAT1N,SPRAT2N,SPRAT3N,SPRAT4N,SPRAT5N,&
   &SPCOR,SPAC)
ENDIF

! * storage in Fourier coefficients.
IF (LRETCFOU) THEN
  CALL SUSPECTCFOU
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE GRIDPOINT OROGRAPHY.
!              -------------------------------


!*       3.1   INITIALIZE GRIDPOINT OROGRAPHY

IF(LECMWF) THEN
  IF(LDINOR.AND.LDSPOR) THEN
    WRITE(NULOUT,'(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
    CALL SUOROG(PSPOR,.FALSE.)
  ENDIF
ELSE
  IF(LDINOR) THEN
    WRITE(NULOUT,'(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
    CALL SUOROG(PSPOR,.FALSE.)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUSPEC
