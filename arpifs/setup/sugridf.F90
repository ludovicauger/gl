SUBROUTINE SUGRIDF(KFILE,PSPOR,LDSPOR,PBLH)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMCT0   , ONLY : N3DINI, LARPEGEF, LCANARI
USE SURFACE_FIELDS_MIX, ONLY : YRSURF, GPOPER
USE YOMDYNCORE, ONLY: LAQUA

!**** *SUGRIDF*  - Routine to initialize the gridpoint fields

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDF(...)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF  file is read
!               KFILE = 4 the CFNGG  file is read
!               KFILE = 6 a climat. file is read
!               KFILE = 8 the CFANS  file is read
!        PSPOR
!        LDSPOR
!        PBLH

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 91-11-15

!     Modifications.
!     --------------
!      02-03-29  Y. Bouteloup : Climatological ozone profiles
!      03-10-01  M.Hamrud : CY28 Cleaning
!      02-07-17  P. Marquet : add VCLIA for aerosol files
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      D.Salmond     22-Nov-2005 Mods for coarser/finer physics
!      06-01-06 A. Alias Sulfate and volcano aerosols added
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      R. El Khatib  26-Nov-2008  Cleaning
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      G.Balsamo     13-Jun-2013 Add lake model fields
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!     ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPOR(:) 
LOGICAL           ,INTENT(OUT)   :: LDSPOR 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(OUT)   :: PBLH(YRGEM%NGPTOT) 

!     ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JV, ICLI  
INTEGER(KIND=JPIM) :: JBL

LOGICAL :: LLINT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gpnorm2.intfb.h"
#include "gpnorm3.intfb.h"
#include "sugrclia.intfb.h"
#include "sugrida.intfb.h"
#include "sugridg.intfb.h"
#include "sugridva.intfb.h"
#include "gp_sstaqua.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDF',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & SD_VA=>YRSURF%SD_VA, SD_VC=>YRSURF%SD_VC, SD_VF=>YRSURF%SD_VF, &
 & SD_VV=>YRSURF%SD_VV, SD_WS=>YRSURF%SD_WS, SD_WW=>YRSURF%SD_WW, &
 & SP_RR=>YRSURF%SP_RR, SP_SB=>YRSURF%SP_SB, SP_SG=>YRSURF%SP_SG, &
 & SP_SL=>YRSURF%SP_SL, YSD_VAD=>YRSURF%YSD_VAD, YSD_VCD=>YRSURF%YSD_VCD, &
 & YSD_VFD=>YRSURF%YSD_VFD, YSD_VVD=>YRSURF%YSD_VVD, YSD_VXD=>YRSURF%YSD_VXD, &
 & YSD_WSD=>YRSURF%YSD_WSD, YSD_WWD=>YRSURF%YSD_WWD, YSP_RRD=>YRSURF%YSP_RRD, &
 & YSP_SBD=>YRSURF%YSP_SBD, YSP_SGD=>YRSURF%YSP_SGD, YSP_SLD=>YRSURF%YSP_SLD)
!     ------------------------------------------------------------------
!*       1.    SET DEFAULT VALUES FOR FIELDS.
!              ------------------------------

CALL GSTATS(26,0)

DO JBL=1,NGPBLKS
  CALL GPOPER('SETDEFAULT',YRSURF,KBL=JBL)
ENDDO
!     ------------------------------------------------------------------
!*       3.    READ IN FIELDS FROM ARPEGE FILE.
!              -------------------------------

IF (LARPEGEF.AND.(N3DINI == 0 .OR. N3DINI == 3 )) THEN
  IF (KFILE /= 6) THEN
    CALL SUGRIDA(KFILE)
    IF (YSD_VXD%NUMFLDS > 0) THEN
      LLINT=LCANARI 
      CALL SUGRCLIA(LLINT,ICLI)
      IF ((LLINT .AND. ICLI /=2).AND..NOT.LCANARI) THEN
        WRITE(NULOUT,'('' LLINT = '',L2, '' ICLI = '',I2,&
         & '' LCANARI = '',L2)')  LLINT,ICLI,LCANARI  
        CALL ABOR1('SUGRIDF : SUGRCLIA FAILED')
      ENDIF
    ENDIF
  ELSE
    CALL SUGRIDVA
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       4.    READ IN FIELDS FROM GRIB FILE.
!              -----------------------------

IF (.NOT.LARPEGEF.AND.(N3DINI == 0 .OR. N3DINI == 3 )) THEN
  IF (PRESENT(PBLH)) THEN
    CALL SUGRIDG(KFILE,LDSPOR,PBLH=PBLH)
  ELSE
    CALL SUGRIDG(KFILE,LDSPOR)
  ENDIF
ENDIF

IF (LAQUA) THEN
  CALL GP_SSTAQUA(YRGSGEOM_NB%GEMU,YRGSGEOM_NB%GELAM,SP_SB,SP_SG,SP_RR,SD_VF)
ENDIF

!*       7.    GRID-POINT NORMS
!              ----------------

WRITE(NULOUT,'(A)') ' SUGRIDF: STATISTICS FOR ALL SURFACE FIELDS'
IF (YSP_SBD%NUMFLDS>0) THEN
  DO JV=1,YSP_SBD%NUMFLDS
    WRITE(NULOUT,'(A,I4)') ' SOILB, FIELD ',JV
    CALL GPNORM3(SP_SB,YSP_SBD%NUMFLDS,JV,KLEVS=YSP_SBD%NLEVS,LDLEVELS=.TRUE.)
  ENDDO
ENDIF
IF (YSP_SGD%NUMFLDS>0) THEN
  WRITE(NULOUT,'(A)') ' SNOWG '
  CALL GPNORM2(YSP_SGD%NUMFLDS,1,SP_SG)
ENDIF
IF (YSP_SLD%NUMFLDS>0) THEN
  WRITE(NULOUT,'(A)') ' LAKEB '
  CALL GPNORM2(YSP_SLD%NUMFLDS,1,SP_SL)
ENDIF
IF (YSP_RRD%NUMFLDS>0) THEN
  WRITE(NULOUT,'(A)') ' RESVR '
  CALL GPNORM2(YSP_RRD%NUMFLDS,1,SP_RR)
ENDIF
IF (YSD_WSD%NUMFLDS>0) THEN
  WRITE(NULOUT,'(A)') ' FROM WAM '
  CALL GPNORM2(YSD_WSD%NUMFLDS,1,SD_WS)
ENDIF
IF (YSD_WWD%NUMFLDS>0) THEN
  WRITE(NULOUT,'(A)') ' TO WAM '
  CALL GPNORM2(YSD_WWD%NUMFLDS,1,SD_WW)
ENDIF

    
IF (YSD_VFD%NUMFLDS > 0) THEN
  WRITE(NULOUT,'(A)') ' VARSF'
  CALL GPNORM2(YSD_VFD%NUMFLDS,1,SD_VF)
ENDIF
IF (YSD_VVD%NUMFLDS > 0) THEN
  WRITE(NULOUT,'(A)') ' VCLIV'
  CALL GPNORM2(YSD_VVD%NUMFLDS,1,SD_VV)
ENDIF
IF (YSD_VAD%NUMFLDS > 0) THEN
  WRITE(NULOUT,'(A)') ' VCLIA'
  CALL GPNORM2(YSD_VAD%NUMFLDS,1,SD_VA)
ENDIF
IF (YSD_VCD%NUMFLDS > 0) THEN
  WRITE(NULOUT,'(A)') ' VO3ABC'
  CALL GPNORM2(YSD_VCD%NUMFLDS,1,SD_VC)
ENDIF

CALL GSTATS(26,1)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRIDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDF
