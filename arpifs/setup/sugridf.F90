SUBROUTINE SUGRIDF(LDFIRST,KFILE,PSPOR,LDINOR,LDSPOR,PBLH)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGLG    ,NPROMA
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVOC     ,NVSO     ,&
 & NVEG     ,NVSC     ,NVSG     ,NVRS     ,NVWV     ,&
 & NVXP     ,NVXP2    ,NCOC     ,NCSS     ,NCSV     ,&
 & NCSN     ,NCWV     ,NCXP     ,NVSF     ,NVCLIP   ,&
 & NVCLIV   ,NVCLIX   ,NVCAN    ,NVO3ABC  ,NVCLIA
USE YOMGEM   , ONLY : NGPTOT   
USE YOMCT0   , ONLY : N3DINI   ,LARPEGEF ,LCANARI
USE YOMGPPB  , ONLY : GPPBUF
USE YOMPHY   , ONLY : LSOLV    ,LO3ABC
USE YOMPHYDS , ONLY : OCEANDF  ,SOILBDF  ,VEGETDF  ,SNOWCDF  ,&
 & SNOWGDF  ,RESVRDF  ,WAVESDF  ,EXTRPDF  ,XTRP2DF  ,&
 & VARSFDF  ,VCLIPDF  ,VCLIVDF  ,VCLIXDF  ,FCANRIDF ,&
 & NFLDPTP  ,VO3ABCDF ,VCLIADF
USE PTRGPD   , ONLY : MVARSF   ,MVFZ0F   ,MVFALBF  ,&
 & MVFEMISF ,MVFVEG   ,MVCLIV   ,MVVRSMIN ,MVVLAI   ,&
 & MVVHV    ,MVVZ0H   ,MVVALV   ,MVO3A    ,MVO3B    ,&
 & MVO3C    ,MVO3ABC  ,MVCLIA   ,MVAESEA  ,MVAELAN  ,&
 & MVAESOO  ,MVAEDES

#ifdef DOC

!**** *SUGRIDF*  - Routine to initialize the gridpoint fields

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUGRIDF(KFILE)*

!        Explicit arguments :
!        --------------------
!        LDFIRST
!        KFILE : an indicator for which file is to be read
!               KFILE = 0 the CFNISH file is read
!               KFILE = 1 the CFNGSH file is read
!               KFILE = 2 the CFNRF  file is read
!               KFILE = 4 the CFNGG  file is read
!               KFILE = 5 the CFNPL  file is read
!               KFILE = 6 a climat. file is read
!               KFILE = 8 the CFANS  file is read
!        PSPOR
!        LDINOR
!        LDSPOR
!        PBLH

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.     SUGRIDASM/DM - read from ARPEGE file
!     ----------     SUGRIDG - read from GRIB file
!                    SUGRCLIA- read climatology from ARPEGE file
!                    SUGRCLIG- read climatology from GRIB file
!                    SUGRIDVA- read climatology from climat. file
!                    SC2WRG  - write gridpoint workfile (buffer)
!                    SC2RDG  - read gridpoint workfile (buffer)
!                    MIOBUFR - IO setup routine (MIO package)
!                    MIOSREC - IO setup routine (MIO package)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-11-15
!                   92-02-29  J.-J. Morcrette (ECMWF physics)
!                   92-03-25   R. El Khatib ( check file with namelist)
!                   92-04-20  R. E.K. and J.-F. G. (reduced grid, etc..)
!                   92-05-05  W. Maurel and P. Le Moigne (vegetation scheme)
!                   93-05-15  M.Hamrud (read from GRIB file)
!                   93-12-10  F.Rabier (write surface fields for trajectory)
!                   94-03-03  R. El Khatib (Full-POS inplementation)
!                   94-10-07  EB and DG (implementation of ISBA)
!                   95-08-10  DG (modify some climatological fields - ISBA)
!                   97-05-02  DG (modify some more fields - ISBA)
!                   97-08-20  DG (call to SUGRIDVA and so on)
!                   97-12-01  R. El Khatib (arg. IFILE to SUGRCLIA)
!                   97-12-01  R. El Khatib (SM/DM to SUCACLIA, SUGRCLIA & SUGRIDVA)
!                   98-08-10  K. YESSAD: removal of LRPOLE option.
!                             - removal of LRPOLE in YOMCT0.
!                             - removal of LLPOLE and code under LRPOLE, LLPOLE.
!                             - one can read ARPEGE files with or without 
!                               poles, but polar values are never copied 
!                               in arrays ZFIELD, ZGPP, GPPBUF from now on.
!      00-02-16 R. El Khatib Unification of SUGRCLIASM-DM with SUCACLIASM-DM 
!                            => new unified subroutine = SUGRCLIA
!                   00-10-26  M.Fisher : added optional argument PBLH
!                   00-10-25  DG (albedo of vegetation)
!                   02-03-29  Y. Bouteloup : Climatological ozone profiles
!                   03-10-01  M.Hamrud : CY28 Cleaning
!                   02-07-17  P. Marquet : add VCLIA for aerosol files
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY:
LOGICAL           ,INTENT(IN)    :: LDFIRST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPOR(:) 
LOGICAL                          :: LDINOR ! Argument NOT used
LOGICAL           ,INTENT(OUT)   :: LDSPOR 
REAL(KIND=JPRB)   ,OPTIONAL,INTENT(INOUT) :: PBLH(NGPTOT) 
! === END OF INTERFACE BLOCK ===

!     ----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFIELD(NGPTOT,NGPP+NVSF+NVCLIP+NVCLIV+NVCLIX+NVO3ABC+NVCLIA)
REAL(KIND=JPRB) :: ZGPP(NPROMA,NGP)

INTEGER(KIND=JPIM) :: IDEB, IEND, IFIELD, IFIELDS, IFIN, IFIRST,&
 & IGLN, IGLS, &
 & IPCT, IST, JC, JF, JFLD, &
 & JGP, JL, JROF, JSTGLO, JV, ICLI  

LOGICAL :: LLINT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

INTERFACE
#include "sc2wrg.h"
#include "sugridg.h"
#include "sc2rdg.h"
#include "gpnorm2.h"
END INTERFACE

#include "abor1.intfb.h"
#include "sucacliadm.intfb.h"
#include "sugrclia.intfb.h"
#include "sugridadm.intfb.h"
#include "sugridvadm.intfb.h"

!     ------------------------------------------------------------------
!*       1.    SET DEFAULT VALUES FOR PROGNOSTIC FIELDS.
!              ----------------------------------------

IF (LHOOK) CALL DR_HOOK('SUGRIDF',0,ZHOOK_HANDLE)
CALL GSTATS(26,0)
IFIELDS=NGPP+NVSF+NVCLIP+NVCLIV+NVCLIX+NVO3ABC+NVCLIA
CALL GSTATS(1407,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JROF)
DO JROF=1,NGPTOT
  DO JFLD=1,IFIELDS
    ZFIELD(JROF,JFLD)=0.0_JPRB
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1407,1)

IGLN=1
IGLS=NDGLG

!*       1.1   OCEAN

CALL GSTATS(1954,0)
IFIELD=0
DO JC=1,NCOC
  DO JV=1,NVOC
    IFIELD=IFIELD+1
    DO JROF=1,NGPTOT
      ZFIELD(JROF,IFIELD) = OCEANDF(JC,JV)
    ENDDO
  ENDDO
ENDDO

!*       1.2   SOILB

DO JC=1,NCSS
  DO JV=1,NVSO
    IFIELD=IFIELD+1
    DO JROF=1,NGPTOT
      ZFIELD(JROF,IFIELD) = SOILBDF(JC,JV)
    ENDDO
  ENDDO
ENDDO

!*       1.3   VEGET

DO JC=1,NCSV
  DO JV=1,NVEG
    IFIELD=IFIELD+1
    DO JROF=1,NGPTOT
      ZFIELD(JROF,IFIELD) = VEGETDF(JC,JV)
    ENDDO
  ENDDO
ENDDO

!*       1.4   SNOWC

DO JC=1,NCSN
  DO JV=1,NVSC
    IFIELD=IFIELD+1
    DO JROF=1,NGPTOT
      ZFIELD(JROF,IFIELD) = SNOWCDF(JC,JV)
    ENDDO
  ENDDO
ENDDO

!*       1.5   SNOWG

DO JV=1,NVSG
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = SNOWGDF(JV)
  ENDDO
ENDDO

!*       1.6   RESVR

DO JV=1,NVRS
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = RESVRDF(JV)
  ENDDO
ENDDO

!*       1.7   WAVES

DO JC=1,NCWV
  DO JV=1,NVWV
    IFIELD=IFIELD+1
    DO JROF=1,NGPTOT
      ZFIELD(JROF,IFIELD) = WAVESDF(JC,JV)
    ENDDO
  ENDDO
ENDDO

!*       1.8   EXTRP

DO JC=1,NCXP
  DO JV=1,NVXP
    IFIELD=IFIELD+1
    DO JROF=1,NGPTOT
      ZFIELD(JROF,IFIELD) = EXTRPDF(JC,JV)
    ENDDO
  ENDDO
ENDDO

!*       1.9   XTRP2

DO JV=1,NVXP2
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = XTRP2DF(JV)
  ENDDO
ENDDO

!*       1.10  CANRI

DO JC=1,NVCAN
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = FCANRIDF(JC)
  ENDDO
ENDDO

!     ------------------------------------------------------------------
!*       2.    SET DEFAULT VALUES FOR CLIMATOLOGICAL FIELDS.
!              --------------------------------------------

!*       2.1   VARSF

DO JV=1,NVSF
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = VARSFDF(JV)
  ENDDO
ENDDO

!*       2.2   VCLIP

DO JV=1,NVCLIP
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = VCLIPDF(JV)
  ENDDO
ENDDO

!*       2.3   VCLIV

DO JV=1,NVCLIV
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = VCLIVDF(JV)
  ENDDO
ENDDO

!*       2.4   VCLIA

DO JV=1,NVCLIA
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = VCLIADF(JV)
  ENDDO
ENDDO

!*       2.5   VO3ABC

DO JV=1,NVO3ABC
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = VO3ABCDF(JV)
  ENDDO
ENDDO

!*       2.6   VCLIX

DO JV=1,NVCLIX
  IFIELD=IFIELD+1
  DO JROF=1,NGPTOT
    ZFIELD(JROF,IFIELD) = VCLIXDF(JV)
  ENDDO
ENDDO

CALL GSTATS(1954,1)

IF (KFILE == 6) IFIELD=NVSF+NVCLIP+NVCLIV+NVO3ABC+NVCLIA

!     ------------------------------------------------------------------
!*       3.    READ IN FIELDS FROM ARPEGE FILE.
!              -------------------------------

IDEB=IGLN
IFIN=IGLS
IF (LARPEGEF) THEN
  IF (KFILE /= 6) THEN
    CALL SUGRIDADM(LDFIRST,KFILE,IDEB,IFIN,IFIELDS,ZFIELD)
    IF (NVCLIX > 0) THEN
      IFIRST=NGPP+NVSF+NVCLIP+NVCLIV+NVO3ABC+NVCLIA+1
      LLINT=LCANARI 
!     Waiting F. Taillefer to validate the replacement of SUCA* :
      IF (LCANARI) THEN
        CALL SUCACLIADM(IDEB,IFIN,IFIELDS,IFIRST,ZFIELD)
      ELSE
        CALL SUGRCLIA(LLINT,IFIELDS,IFIRST,ZFIELD,ICLI)
      ENDIF
      IF ((LLINT .AND. ICLI /=2).AND..NOT.LCANARI) THEN
        WRITE(NULOUT,'('' LLINT = '',L2, '' ICLI = '',I2,&
         & '' LCANARI = '',L2)')  LLINT,ICLI,LCANARI  
        CALL ABOR1('SUGRIDF : SUGRCLIA FAILED')
      ENDIF
    ENDIF
  ELSE
    IFIRST=NGPP+1
    CALL SUGRIDVADM(IDEB,IFIN,IFIELD,IFIRST,ZFIELD)
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       4.    READ IN FIELDS FROM GRIB FILE.
!              -----------------------------

IF (.NOT.LARPEGEF.AND.N3DINI == 0) THEN
  IF (PRESENT(PBLH)) THEN
    CALL SUGRIDG(KFILE,IFIELDS,ZFIELD,PSPOR,LDINOR,LDSPOR,PBLH)
  ELSE
    CALL SUGRIDG(KFILE,IFIELDS,ZFIELD,PSPOR,LDINOR,LDSPOR)
  ENDIF
ENDIF

CALL GSTATS(1408,0)
!$OMP PARALLEL DO SCHEDULE(STATIC)&
!$OMP&PRIVATE(JSTGLO,IEND,IST,IPCT,JROF,JGP,JF,JL,ZGPP)
DO JSTGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IST=1
  IPCT=1

!*       6.4   FILL BUFFER - USUAL CASE

  IF (KFILE /= 6) THEN
    DO JROF=1,NPROMA
      DO JGP= 1,NGP
        ZGPP(JROF,JGP)=0.0_JPRB
      ENDDO
    ENDDO
    IF (LSOLV) THEN
      DO JROF=1,NPROMA
        ZGPP(JROF,MVVHV)=1.0_JPRB
      ENDDO
    ENDIF
    DO JF=1,IFIELD
      DO JL=1,IEND
        ZGPP(JL,NFLDPTP(JF))=ZFIELD(JSTGLO+JL-1,JF)
      ENDDO
    ENDDO

!*       6.5   READ AND MODIFY BUFFER - KFILE=6

  ELSE
    CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGPP)
    DO JL=1,IEND
!       * VARSF : VFZ0F   g*surface roughness length
      ZGPP(JL,MVFZ0F  ) = ZFIELD(JSTGLO+JL-1,MVFZ0F  -MVARSF+1)
!       * VARSF : VFALBF  albedo
      ZGPP(JL,MVFALBF ) = ZFIELD(JSTGLO+JL-1,MVFALBF -MVARSF+1)
!       * VARSF : VFEMISF emissivity
      ZGPP(JL,MVFEMISF) = ZFIELD(JSTGLO+JL-1,MVFEMISF-MVARSF+1)
!       * VARSF : VFVEG   fraction of vegetation
      ZGPP(JL,MVFVEG  ) = ZFIELD(JSTGLO+JL-1,MVFVEG  -MVARSF+1)
!       * VCLIV : VVRSMIN minimum surface resistance
      ZGPP(JL,MVVRSMIN) = ZFIELD(JSTGLO+JL-1,MVVRSMIN-MVARSF+1)
!       * VCLIV : VVLAI   leaf area index
      ZGPP(JL,MVVLAI  ) = ZFIELD(JSTGLO+JL-1,MVVLAI  -MVARSF+1)
!       * VCLIV : VVZ0H   g*thermal roughness length
      IF (NVCLIV >= 8)&
       & ZGPP(JL,MVVZ0H) = ZFIELD(JSTGLO+JL-1,MVVZ0H  -MVARSF+1)   
!       * VCLIV : VVALV   albedo of vegetation
      IF (NVCLIV >= 10)&
       & ZGPP(JL,MVVALV) = ZFIELD(JSTGLO+JL-1,MVVALV  -MVARSF+1)   
      IF (NVCLIA >= 4) THEN
        ZGPP(JL,MVAESEA) = ZFIELD(JSTGLO+JL-1,MVAESEA-MVARSF+1) 
        ZGPP(JL,MVAELAN) = ZFIELD(JSTGLO+JL-1,MVAELAN-MVARSF+1) 
        ZGPP(JL,MVAESOO) = ZFIELD(JSTGLO+JL-1,MVAESOO-MVARSF+1) 
        ZGPP(JL,MVAEDES) = ZFIELD(JSTGLO+JL-1,MVAEDES-MVARSF+1) 
      ENDIF
      IF (LO3ABC) THEN
        ZGPP(JL,MVO3A) = ZFIELD(JSTGLO+JL-1,MVO3A-MVARSF+1)
        ZGPP(JL,MVO3B) = ZFIELD(JSTGLO+JL-1,MVO3B-MVARSF+1)
        ZGPP(JL,MVO3C) = ZFIELD(JSTGLO+JL-1,MVO3C-MVARSF+1)
      ENDIF  
    ENDDO
  ENDIF

!*       6.6   WRITE RECORD

  CALL SC2WRG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGPP)
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1408,1)

!     ------------------------------------------------------------------
!*       7.    GRID-POINT NORMS
!              ----------------

WRITE(NULOUT,'(A)') ' SUGRIDF: STATISTICS FOR ALL GPPBUF FIELDS'
IF (NGPP > 0) THEN
  WRITE(NULOUT,'(A)') ' PROGNOSTIC VARIABLES'
  CALL GPNORM2(NGPP,1,GPPBUF)
ENDIF
IF (NVSF > 0) THEN
  WRITE(NULOUT,'(A)') ' VARSF'
  CALL GPNORM2(NVSF,MVARSF,GPPBUF)
ENDIF
IF (LSOLV) THEN
  WRITE(NULOUT,'(A)') ' VCLIV'
  CALL GPNORM2(NVCLIV,MVCLIV,GPPBUF)
ENDIF
IF (NVCLIA > 0) THEN
  WRITE(NULOUT,'(A)') ' VCLIA'
  CALL GPNORM2(NVCLIA,MVCLIA,GPPBUF)
ENDIF
IF (LO3ABC) THEN
  WRITE(NULOUT,'(A)') ' VO3ABC'
  CALL GPNORM2(NVO3ABC,MVO3ABC,GPPBUF)
ENDIF

CALL GSTATS(26,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUGRIDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDF
