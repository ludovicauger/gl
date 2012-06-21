SUBROUTINE SUSPEC(LDFIRST,KFILE,PSPVOR,PSPDIV,PSPT,PSPGFL,&
 & PSPSPD,PSPSVD,PSPNHX,PSPSP,PSPOR,PSPUB,PSPVB,&
 & LDINOR,LDSPOR)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LARPEGEF ,&
 & LNHDYN,   N3DINI   ,LRETCFOU  
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSPEC2
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV
USE YOM_YGFL , ONLY : YGFL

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
!        Modified 02-09-30 by P.Smolikova : d4 in NH (interface to SUSPECA)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

LOGICAL                          :: LDFIRST ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSVD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPNHX(:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPOR(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPUB(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVB(:) 
LOGICAL           ,INTENT(IN)    :: LDINOR 
LOGICAL           ,INTENT(INOUT) :: LDSPOR 

INTEGER(KIND=JPIM) :: JLEV, JSP,JGFL,INUMSPFLDS

LOGICAL :: LLDATA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "suorog.intfb.h"
#include "suspectcfou.intfb.h"
#include "suspeca.intfb.h"
#include "suspecb.intfb.h"
#include "suspecg.intfb.h"
#include "suspecg1.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSPEC',0,ZHOOK_HANDLE)
CALL GSTATS(19,0)

!*       1.    INITIALIZE SPECTRAL FIELDS FOR BAROTROPIC MODELS.
!              -------------------------------------------------

IF(NCONF == 201.OR.NCONF == 421.OR.NCONF == 521.OR.&
   & NCONF == 202.OR.NCONF == 422.OR.NCONF == 522) THEN  

  CALL SUSPECB(KFILE,PSPVOR,PSPDIV,PSPSP,PSPOR)
  LDSPOR=.TRUE.

!      -----------------------------------------------------------

!*       2.    INITIALIZE SPECTRAL FIELDS (3D)
!              -------------------------------

ELSEIF(NCONF == 1 &
   & .OR.NCONF == 401.OR.NCONF == 501.OR.NCONF == 601 &
   & .OR.NCONF == 701.OR.NCONF == 131.OR.NCONF == 801) THEN  

  IF (LARPEGEF.AND.(N3DINI == 0)) THEN

!*       2.1   INITIALIZE SPECTRAL FIELDS FROM *FA* FILE.

    CALL SUSPECA(KFILE,LLDATA,PSPVOR,PSPDIV,PSPT,PSPGFL,&
     & PSPSP,PSPOR,PSPSPD,PSPSVD,PSPNHX,PSPUB,PSPVB,LDINOR)  
    LDSPOR=.TRUE.

  ELSEIF ( N3DINI == 0 ) THEN

!*       2.2   INITIALIZE SPECTRAL FIELDS FROM GRIB FILES

    CALL SUSPECG(KFILE,PSPVOR,PSPDIV,PSPT,PSPGFL,&
     & PSPSPD,PSPSVD,PSPSP,PSPOR,LDINOR,LDSPOR)  

  ELSE

!*       2.2   INITIALIZE SPECTRAL FIELDS FROM ARTIFICIAL DATA

    CALL SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPGFL,&
     & PSPSP,PSPOR,LDINOR,LDSPOR)  

  ENDIF

!*       2.3   INITIALIZE OVERDIMENSIONED SPECTRAL FIELDS

  DO JLEV=NFLEVL+1,NFLSUR
    DO JSP=1,NSPEC2
      PSPVOR(JLEV,JSP) = 0.0_JPRB
      PSPDIV(JLEV,JSP) = 0.0_JPRB
      PSPT  (JLEV,JSP) = 0.0_JPRB
      IF(LNHDYN) THEN
        PSPSPD(JLEV,JSP) = 0.0_JPRB
        PSPSVD(JLEV,JSP) = 0.0_JPRB
        IF (NVDVAR==4 .AND. .NOT.LGWADV) THEN
          PSPNHX(JLEV,JSP) = 0.0_JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO
  IF (KFILE==2) THEN
    INUMSPFLDS=YGFL%NUMSPFLDSJB
  ELSE
    INUMSPFLDS=YGFL%NUMSPFLDS
  ENDIF
  DO JGFL=1,INUMSPFLDS
    DO JLEV=NFLEVL+1,NFLSUR
      DO JSP=1,NSPEC2
        PSPGFL(JLEV,JSP,JGFL) = 0.0_JPRB
      ENDDO
    ENDDO
  ENDDO
   
ENDIF

!*       2.3  INITIALIZE TRANSMISSION COEFFICIENTS FOR SIMPLIFIED
!             RADIATION SCHEME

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
    CALL SUOROG(PSPOR)
  ENDIF
ELSE
  IF(LDINOR) THEN
    WRITE(NULOUT,'(" OROGRAPHY INITIALISED FROM SPECTRAL INPUT")')
    CALL SUOROG(PSPOR)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

CALL GSTATS(19,1)

IF (LHOOK) CALL DR_HOOK('SUSPEC',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPEC
