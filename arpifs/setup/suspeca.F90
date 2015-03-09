SUBROUTINE SUSPECA (KFILE, LDATA, PSPVOR, PSPDIV, PSPT, PSPGFL, PSPSP, &
                  & PSPOR, PSPSPD, PSPSVD, PSPUB, PSPVB, LDINOR)  

!**** *SUSPECA*  - Initialize the spectral fields from FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Initialize the spectral fields of the model from ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *SUSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        KFILE : an indicator for which spectral file is to be read  (I)
!        LDATA : .TRUE. if data is returned from file                (O)
!        PSPVOR etc. - spectral fields                               (O)
!        LDINOR - switch for initializing the orography              (I)

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        see calls below.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      Ryad El Khatib *METEO-FRANCE*
!      Original     : 99-04-23 (replacement of suspecasm/dm)

!     Modifications.
!     --------------
!      R. El Khatib : 03-08-05 gfl
!      R. El Khatib : 03-04-17 Cleanups
!      R. El Khatib : 03-05-14 New interfaces euvgeovd
!      G. Hello     : supress the call to gnhpdvdconv at this level
!      M.Hamrud     : 01-Oct-2003 CY28 Cleaning
!      M.Hamrud     : 10-Jan-2004 CY28R1 Cleaning
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!      R. Brozkova  :  05-07-23 Handle the divergence "X" term not to be read
!      R. El Ouaraini & R. El Khatib : 05-07-28 : New fields for the monitoring
!                     of update frequency of the coupling files for Aladin
!      Y. Bouteloup : 05-10-18 YCVGQ not read even it is spectral
!      K. Yessad    : 28 Feb 2006: cleanings (useless dummies, indentations).
!      Y. Seity     : 23-06 2006: remove YCVGQ specificities and replace by more
!                     general tests on NREQIN
!      R. El Khatib : 30-Mar-2010 reduce overhead of call to spreord
!      P.Marguinaud : 28-05-2010 Change SUMPIOH interface
!      R. El Khatib : 10-Aug-2011 NIOLEVG management
!      R. El Khatib : 01-Feb-2012 Extend I/O processors up to NPRTRV*NSTRIN
!      P.Marguinaud : 26-Apr-2012 Refactor using IOSPECA_MOD + fix bug in PSPGFL
!                                 initialization
!      P.Marguinaud : 11-Sep-2012 Refactor using IOFLDDESC_MOD, add call to SUSPECA_GP
!      P.Marguinaud : 10-Oct-2013 Use DIST_SPEC & EDIST_SPEC
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : N3DINI, LSUSPECA_GP, LELAM
USE YOMMP0   , ONLY : NPRTRV, NPRTRW, MYSETV, NSTRIN, MYSETW, NPRINTLEV
USE IOSPECA_MOD, ONLY : IOSPECA_COUNT,   &
                      & NSPECACT_READ,   &
                      & IOSPECA_START,   &
                      & IOSPECA_FINISH,  &
                      & IOSPECA_SELECTD, &
                      & IOSPECA_VSETOFF, &
                      & IOSPECA_SELECTF

USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE FA_MOD, ONLY : FA_COM, FA_COM_DEFAULT
USE FADUP_MOD, ONLY : FADUPN1, FADUPN2, FADUPN3, FADUPN4, &
                    & FADUP_PARAMS
USE MFIOOPTS_MOD, ONLY : MFIOOPTS_GETOPTS, MFIOOPTS

!     -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFILE 
LOGICAL           ,INTENT(OUT)   :: LDATA 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVOR(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDIV(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPT(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPGFL(:,:,:) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPOR(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSPD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSVD(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPUB(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVB(:) 
LOGICAL           ,INTENT(IN)    :: LDINOR 

!     -------------------------------------------------------------------------

!     ISTRIN : maximum number of I/O procs on a V-set
!     IFLDSPG: total number of fields to read
!     IFLDSPL: total number of fields to read on this processor
!     IFLDSCH: number of fields in each V-set
!     IVSETOFF: V-set offset for re-ordered fields
!     INFD   : number of fields in the current chunk for each I/O processor
!              (local variable with respect to the V-set)
!     IFLDOFF: fields offset after distribution among ISTRIN procs.
!              (local variable with respect to the V-set)
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field read from file
!     ZSPBUFG: a chunk of of spectral buffer fields (global)
!     ZSPBUFL: a chunk of of spectral buffer fields (local)

LOGICAL, PARAMETER :: LLFILE_TO_MODEL = .TRUE.
INTEGER (KIND=JPIM) :: JSETW, JSETV
INTEGER (KIND=JPIM) :: JFLD
INTEGER (KIND=JPIM) :: JFLDG1, JFLDG2
INTEGER (KIND=JPIM) :: IFLDSPG, IFLDSPL
INTEGER (KIND=JPIM) :: I3DINI, IPROC
INTEGER (KIND=JPIM) :: IFLDG, ISTRIN, IOLEV
INTEGER (KIND=JPIM) :: IREP, IUNIT
INTEGER (KIND=JPIM) :: INGRIB, INBITS, ISTRON, IPUILA
INTEGER (KIND=JPIM) :: ILNOMA
LOGICAL   :: LLINOR

INTEGER(KIND=JPIM), POINTER  :: INFD (:), IFLDOFF (:)
INTEGER(KIND=JPIM), TARGET   :: INFD_ALLVSETS (NPRTRW,NPRTRV), IFLDOFF_ALLVSETS (NPRTRW,NPRTRV)
INTEGER(KIND=JPIM) :: IFLDSCH(NPRTRV), IVSETOFF (NPRTRV)
LOGICAL            :: LLEXIST, LLCOSP
LOGICAL            :: LLOPENMP
CHARACTER (LEN=16) :: CLNOMA
INTEGER (KIND=JPIM), ALLOCATABLE :: IFROM (:)
LOGICAL,             ALLOCATABLE :: LLREORD(:)
TYPE (IOFLDDESC),    ALLOCATABLE :: YLFLDSC (:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZSPBUFG (:,:), ZSPBUFL (:,:), ZDATA(:,:)
TYPE (FA_COM),       POINTER :: YLFA
TYPE (FADUP_PARAMS), POINTER :: YLDFP (:)
TYPE (MFIOOPTS) :: YLOPTS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "openfa.intfb.h"
#include "spreord.intfb.h"
#include "sumpioh.intfb.h"
#include "set2pe.intfb.h"
#include "suspeca_gp.intfb.h"
#include "dist_spec.h"
#include "edist_spec.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPECA',0,ZHOOK_HANDLE)
ASSOCIATE(NRESOL=>YRDIM%NRESOL, NSEFRE=>YRDIM%NSEFRE, NSPEC2=>YRDIM%NSPEC2, &
 & NSPEC2G=>YRDIM%NSPEC2G)
!     -------------------------------------------------------------------------

IF (LSUSPECA_GP) THEN
  
  CALL SUSPECA_GP (KFILE, LDATA, PSPVOR, PSPDIV, PSPT, PSPGFL, PSPSP, &
                 & PSPOR, PSPSPD, PSPSVD, PSPUB, PSPVB, LDINOR)  

  CALL SUSPECA_FIXUP

  IF (LHOOK) CALL DR_HOOK('SUSPECA',1,ZHOOK_HANDLE)
  RETURN

ENDIF

CALL MFIOOPTS_GETOPTS (YLOPTS)

!     -------------------------------------------------------------------------

! Preliminar initialisations
ISTRIN=MIN(NSTRIN,NPRTRW)
I3DINI=N3DINI
LLINOR=LDINOR


! Open file
IF (KFILE == 4) THEN
  CALL ABOR1('SUSPECA : BLENDING REMOVED')
ELSE
  LDATA = .TRUE.
ENDIF

! Count fields
CALL IOSPECA_COUNT (NSPECACT_READ, IFLDSPG, LDINOR=LLINOR, K3DINI=I3DINI)

IF (IFLDSPG > 0) THEN

  CALL IOSPECA_START (NSPECACT_READ)

  ! Setup various local variables related to file
  ALLOCATE (YLFLDSC (IFLDSPG))
  CALL IOSPECA_SELECTD (NSPECACT_READ, YLFLDSC, LDINOR=LLINOR, K3DINI=I3DINI)

  ! Setup chunks of fields
  CALL IOSPECA_VSETOFF (YLFLDSC%IVSET, IFLDSCH, IVSETOFF)

  ! Setup distribution among I/O processors

  DO JSETV = 1, NPRTRV
  
    INFD    => INFD_ALLVSETS (:,JSETV)
    IFLDOFF => IFLDOFF_ALLVSETS (:,JSETV)
  
    CALL SUMPIOH (NPRTRW, ISTRIN, IFLDSCH (JSETV), INFD, IFLDOFF)
  
  ENDDO
  
  INFD    => INFD_ALLVSETS (:,MYSETV)
  IFLDOFF => IFLDOFF_ALLVSETS (:,MYSETV)

  ! Read and distribute data

  ! I/O processors read and send fields to their own V-set processors
  IFLDSPL = INFD(MYSETW)

  ALLOCATE (ZSPBUFG (NSPEC2G, IFLDSPL))

  IF (IFLDSPL > 0) THEN

    ALLOCATE (ZDATA (NSEFRE,IFLDSPL))
    ALLOCATE (LLREORD (IFLDSPL))

    CALL OPENFA (KFILE, IUNIT)

    LLOPENMP = (IFLDSPL > 2) .AND. YLOPTS%LFADPT_OPENMP

    IF (LLOPENMP) THEN
      CALL FADUPN1 (YLDFP, IUNIT)
      IUNIT = - IUNIT
    ENDIF


!$OMP PARALLEL PRIVATE (YLFA, JFLD, IFLDG, IOLEV, IREP, CLNOMA, ILNOMA,  &
!$OMP&                  LLEXIST, LLCOSP, INGRIB, INBITS, ISTRON, IPUILA) &
!$OMP& IF (LLOPENMP)

    IF (LLOPENMP) THEN
      CALL FADUPN2 (YLFA, YLDFP, IUNIT)
    ELSE
      YLFA => FA_COM_DEFAULT
    ENDIF

!$OMP DO SCHEDULE (DYNAMIC, 1)
    DO JFLD = 1, IFLDSPL 

      IFLDG = IVSETOFF(MYSETV) + IFLDOFF(MYSETW) + JFLD
      IOLEV = YLFLDSC(IFLDG)%IOLEV

      IF (NPRINTLEV > 0) THEN
        CALL FANFAN_MT (YLFA, IREP, IUNIT, YLFLDSC(IFLDG)%CPREF, IOLEV, &
                      & YLFLDSC(IFLDG)%CSUFF, CLNOMA, ILNOMA)
        WRITE (NULOUT, '("SUSPECA:  ",I4," ",A," READ FROM UNIT = ",I3)') JFLD, CLNOMA, IUNIT
      ENDIF

      CALL FANION_MT (YLFA, IREP, IUNIT, YLFLDSC(IFLDG)%CPREF, IOLEV, YLFLDSC(IFLDG)%CSUFF, &
                    & LLEXIST, LLCOSP, INGRIB, INBITS, ISTRON, IPUILA)

      IF (.NOT. LLCOSP) THEN
        CALL ABOR1 ('SUSPECA: FIELD IS NOT SPECTRAL : '//TRIM (YLFLDSC(IFLDG)%CSUFF))
      ENDIF

      LLREORD(JFLD) = (.NOT.(INGRIB==-1 .OR. INGRIB==3))         

      IF (LLREORD(JFLD)) THEN
        CALL FACILE_MT (YLFA, IREP, IUNIT, YLFLDSC(IFLDG)%CPREF, IOLEV, &
                      & YLFLDSC(IFLDG)%CSUFF, ZDATA(1,JFLD), LLCOSP)
      ELSE
        CALL FACILE_MT (YLFA, IREP, IUNIT, YLFLDSC(IFLDG)%CPREF, IOLEV, &
                      & YLFLDSC(IFLDG)%CSUFF, ZSPBUFG(1,JFLD), LLCOSP) 
      ENDIF

    ENDDO
!$OMP ENDDO

    IF (LLOPENMP) THEN
      CALL FADUPN3 (YLFA, YLDFP, IUNIT)
    ENDIF

!$OMP END PARALLEL

    IF (LLOPENMP) THEN
      CALL FADUPN4 (YLDFP)
      IUNIT = - IUNIT
    ENDIF

    CALL FAIRME (IREP, IUNIT, 'KEEP')

    IF (ALL (LLREORD)) THEN
      CALL SPREORD(IFLDSPL,ZDATA,ZSPBUFG,LLFILE_TO_MODEL)
    ELSE
      DO JFLD = 1, IFLDSPL 
        IF (LLREORD(JFLD)) THEN
          CALL SPREORD(1,ZDATA(1,JFLD),ZSPBUFG(1,JFLD),LLFILE_TO_MODEL)
        ENDIF
      ENDDO
    ENDIF

    DEALLOCATE (ZDATA)
    DEALLOCATE (LLREORD)

  ENDIF

  ALLOCATE (IFROM (IFLDSPG))
  DO JSETV = 1, NPRTRV
    DO JSETW = 1, NPRTRW
      JFLDG1 = IVSETOFF (JSETV) + IFLDOFF_ALLVSETS (JSETW, JSETV) + 1 
      JFLDG2 = IVSETOFF (JSETV) + IFLDOFF_ALLVSETS (JSETW, JSETV) + INFD_ALLVSETS (JSETW, JSETV)
      CALL SET2PE (IPROC, 0, 0, JSETW, JSETV)
      IFROM (JFLDG1:JFLDG2) = IPROC
    ENDDO
  ENDDO

  ALLOCATE (ZSPBUFL (NSPEC2, SUM (INFD)))

  IF (LELAM) THEN
    CALL EDIST_SPEC (PSPECG=ZSPBUFG, KFDISTG=IFLDSPG, KFROM=IFROM, KRESOL=NRESOL, &
                   & KVSET=YLFLDSC%IVSET, PSPEC=ZSPBUFL, LDIM1_IS_FLD=.FALSE.)
  ELSE
    CALL DIST_SPEC (PSPECG=ZSPBUFG, KFDISTG=IFLDSPG, KFROM=IFROM, KRESOL=NRESOL, &
                 & KVSET=YLFLDSC%IVSET, PSPEC=ZSPBUFL, LDIM1_IS_FLD=.FALSE.)
  ENDIF
  
  DEALLOCATE(ZSPBUFG)
  DEALLOCATE (IFROM)

  CALL IOSPECA_SELECTF (NSPECACT_READ, SUM (INFD), IVSETOFF(MYSETV), 0, YLFLDSC, ZSPBUFL, &
                      & PSPVOR=PSPVOR, PSPDIV=PSPDIV, PSPT=PSPT,     PSPGFL=PSPGFL,       &
                      & PSPSP=PSPSP,   PSPOR=PSPOR,   PSPSPD=PSPSPD, PSPSVD=PSPSVD)

  DEALLOCATE (ZSPBUFL)

! Compute Vorticity, Divergence & mean wind from geographical wind

  CALL IOSPECA_FINISH (NSPECACT_READ, &
                     & PSPVOR=PSPVOR, PSPDIV=PSPDIV, &
                     & PSPUB=PSPUB, PSPVB=PSPVB)

! Release descriptors

  DEALLOCATE (YLFLDSC)

  CALL SUSPECA_FIXUP

ENDIF ! (IFLDSPG > 0)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPECA',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE SUSPECA_FIXUP

USE YOM_YGFL , ONLY : YGFL
USE YOMDIMV  , ONLY : YRDIMV

#include "suspsp.intfb.h"

INTEGER (KIND=JPIM) :: JGFL, JLEV, JSP
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:)

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUSPECA:SUSPECA_FIXUP',0,ZHOOK_HANDLE)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVL=>YRDIMV%NFLEVL)

  ! special treatment of Spectral GFL not read in initial file
DO JGFL=1, NUMFLDS
  IF (YCOMP(JGFL)%LSP) THEN
    IF ( YCOMP(JGFL)%NREQIN== -1) THEN
      DO JLEV=1,NFLEVL
        DO JSP=2,NSPEC2
          PSPGFL(JLEV,JSP,YCOMP(JGFL)%MPSP) = 0._JPRB
        ENDDO  
        IF (MYSETW == 1) THEN
          PSPGFL(JLEV,1,YCOMP(JGFL)%MPSP)=YCOMP(JGFL)%REFVALI
        ELSE
          PSPGFL(JLEV,1,YCOMP(JGFL)%MPSP)=0._JPRB
        ENDIF
      ENDDO  
    ENDIF  
  ENDIF
ENDDO

DO JGFL=1, NUMFLDS
  IF (YCOMP(JGFL)%LSP) THEN
    IF ( YCOMP(JGFL)%NREQIN== 0) THEN
      DO JLEV=1,NFLEVL
        DO JSP=1,NSPEC2
          PSPGFL(JLEV,JSP,YCOMP(JGFL)%MPSP) = 0._JPRB
        ENDDO 
      ENDDO  
    ENDIF  
  ENDIF
ENDDO

  ! Ensure the pronostic variable is Ln(Ps)

! unless KFILE=3 (file contains increments)
IF (KFILE /= 3) THEN
  IF (I3DINI == 0) THEN
    ! Copy argument to ZSP to avoid an explicit interface 
    ALLOCATE(ZSP(NSPEC2))
    ZSP(:)=PSPSP(:)
    CALL SUSPSP(ZSP)
    PSPSP(:)=ZSP(:)
    DEALLOCATE(ZSP)
  ENDIF
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPECA:SUSPECA_FIXUP',1,ZHOOK_HANDLE)

END SUBROUTINE SUSPECA_FIXUP

END SUBROUTINE SUSPECA


