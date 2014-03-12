SUBROUTINE SUSPECA(KFILE,LDATA,PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,PSPOR,PSPSPD, &
 & PSPSVD,PSPNHX,PSPUB,PSPVB,LDINOR)  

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
!      J. Masek     : 01-06-25 rescaling of new NH variables
!      R. El Khatib : 01-05-10 Harmonization with wrspeca; rm blending (dead)
!      R. El Khatib : 01-08-07 Pruning options
!      C. Fischer   : 02-03-08 Removed test on n3dini when calling gnhpdvdconv
!      P. Smolikova : 02-09-30 rescaling of d4 if NH
!      K. YESSAD    : 02-11-14 some cleanings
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
!     -------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMDIM,   ONLY : NFLEVG, NSPEC2G, NSPEC2, NFLEVL, NSEFRE, NIOLEVG 
USE YOMSPBD , ONLY : LSPBDC
USE YOMCT0,   ONLY : N3DINI, NPRTRV, NPRTRW     
USE YOMMP,    ONLY : MYPROC, MYSETV, NSTRIN, MYSETW  
USE YOMMPG,   ONLY : NPOSSP
USE YOM_YGFL, ONLY : YGFL, YGFLC
USE IOSPECA_MOD, ONLY : IOSPECA_COUNT,   &
                      & NSPECACT_READ,   &
                      & IOSPECA_START,   &
                      & IOSPECA_FINISH,  &
                      & IOSPECA_SELECTD, &
                      & IOSPECA_SELECTF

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
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPNHX(:,:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPUB(:) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVB(:) 
LOGICAL           ,INTENT(IN)    :: LDINOR 

!     -------------------------------------------------------------------------

!     ISTRIN : maximum number of I/O procs on a V-set
!     IFLDSPG: total number of fields to read
!     IFLDSCH: number of fields in each V-set
!     IVSETOFF: V-set offset for re-ordered fields
!     INFD   : number of fields in the current chunk for each I/O processor
!              (local variable with respect to the V-set)
!     IFLDOFF: fields offset after distribution among ISTRIN procs.
!              (local variable with respect to the V-set)
!     CLPREF : prefix of fields to read 
!     CLSUFF : suffix of fields to read
!     ILEVG  : global level of fields to read
!     ILEVL  : local level of fields to send/receive
!     IVSET  : vertical set each field belongs (for 2nd level of distribution)
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field read from file
!     ZSPBUFG: a chunk of of spectral buffer fields (global)
!     ZSPBUFL: a chunk of of spectral buffer fields (local)
!     ISPOFF : offset of spectral coefficient

INTEGER(KIND=JPIM) :: JSETV, JGFL, JSP, JFLD, JSETW, JLEV
INTEGER(KIND=JPIM) :: IFLDSPG, ISPOFF, I3DINI, IPROC
INTEGER(KIND=JPIM) :: IFLDG, IDEB, IFIN, IINDEX, ISTRIN, IOLEV
INTEGER(KIND=JPIM) :: INFD(NPRTRW), IFLDOFF(NPRTRW), IREP, IUNTIN
INTEGER(KIND=JPIM) :: INGRIB, INBITS, ISTRON, IPUILA
INTEGER(KIND=JPIM) :: IDATEF(11)
LOGICAL, PARAMETER :: LLFILE_TO_MODEL = .TRUE.
LOGICAL   :: LLINOR

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVG (:), IVSET (:), ILEVL (:), IVSETOFF(:) 
INTEGER(KIND=JPIM), ALLOCATABLE :: IFLDSCH(:)
LOGICAL,            ALLOCATABLE :: LLREORD(:)
LOGICAL :: LLEXIST, LLCOSP
CHARACTER (LEN = 4), ALLOCATABLE :: CLPREF(:)
CHARACTER (LEN = 12), ALLOCATABLE :: CLSUFF(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPBUFG (:,:), ZSPBUFL (:,:), ZDATA(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSP(:)
LOGICAL :: LLISIO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     -------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "disspec0.intfb.h"
#include "openfa.intfb.h"
#include "spreord.intfb.h"
#include "sumpioh.intfb.h"
#include "suspsp.intfb.h"
#include "set2pe.intfb.h"

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSPECA',0,ZHOOK_HANDLE)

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
  CALL SUMPIOH (NPRTRW, ISTRIN, LDISIO=LLISIO, KMYPROC=MYSETW)
  IF (LLISIO) THEN
    CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)
  ENDIF
  IF(KFILE == 91 .AND. LSPBDC) I3DINI=7
ENDIF

! Count fields

CALL IOSPECA_COUNT (NSPECACT_READ, IFLDSPG, LDINOR=LLINOR, K3DINI=I3DINI)

IF (IFLDSPG > 0) THEN

  CALL IOSPECA_START (NSPECACT_READ)


! Setup various local variables related to file

  ALLOCATE (CLPREF (IFLDSPG), CLSUFF( IFLDSPG), ILEVG (IFLDSPG), &
          & ILEVL (IFLDSPG), IVSET (IFLDSPG))


  IF(KFILE == 91 .AND. LSPBDC) THEN
    CALL IOSPECA_SELECTD (NSPECACT_READ, CLPREF, ILEVG, ILEVL, CLSUFF, IVSET,&
                        & LDINOR=.FALSE.)
  ELSE
    CALL IOSPECA_SELECTD (NSPECACT_READ, CLPREF, ILEVG, ILEVL, CLSUFF, IVSET, &
                        & LDINOR=LLINOR, K3DINI=I3DINI)
  ENDIF

! Setup chunks of fields

  ALLOCATE(IFLDSCH(NPRTRV))
  ALLOCATE(IVSETOFF(NPRTRV))

  DO JSETV = 1, NPRTRV
    IFLDSCH (JSETV)  = COUNT (IVSET == JSETV)
  ENDDO

  IVSETOFF (1) = 0 
  DO JSETV = 2, NPRTRV
    IVSETOFF (JSETV) = IFLDSCH (JSETV-1) + IVSETOFF (JSETV-1)
  ENDDO

! Setup distribution among I/O processors
  CALL SUMPIOH(NPRTRW,ISTRIN,IFLDSCH(MYSETV),INFD,IFLDOFF)

! Read and distribute data

! I/O processors read and send fields to their own V-set processors

  IF (INFD(MYSETW) > 0) THEN

    ALLOCATE (ZSPBUFG (NSPEC2G,INFD(MYSETW)))
    ALLOCATE (ZDATA (NSEFRE,INFD(MYSETW)))
    ALLOCATE (LLREORD (INFD(MYSETW)))

    DO JFLD = 1, INFD(MYSETW) 

      IFLDG = IVSETOFF(MYSETV) + IFLDOFF(MYSETW) + JFLD
      IOLEV = ILEVG(IFLDG) + NIOLEVG - NFLEVG

      CALL FANION (IREP, IUNTIN, CLPREF(IFLDG), IOLEV, CLSUFF(IFLDG), &
       & LLEXIST, LLCOSP, INGRIB, INBITS, ISTRON, IPUILA)

      LLREORD(JFLD) = (.NOT.(INGRIB==-1 .OR. INGRIB==3))         

      IF (LLREORD(JFLD)) THEN

        CALL FACILE (IREP, IUNTIN, CLPREF(IFLDG), IOLEV, &
                   & CLSUFF(IFLDG), ZDATA(1,JFLD), LLCOSP)

      ELSE

        CALL FACILE (IREP, IUNTIN, CLPREF(IFLDG), IOLEV, &
                   & CLSUFF(IFLDG), ZSPBUFG(1,JFLD), LLCOSP) 

      ENDIF

    ENDDO

    IF (ALL (LLREORD)) THEN

      CALL SPREORD(INFD(MYSETW),ZDATA,ZSPBUFG,LLFILE_TO_MODEL)

    ELSE

      DO JFLD = 1, INFD(MYSETW) 
        IF (LLREORD(JFLD)) THEN
          CALL SPREORD(1,ZDATA(1,JFLD),ZSPBUFG(1,JFLD),LLFILE_TO_MODEL)
        ENDIF
      ENDDO

    ENDIF

    DEALLOCATE (ZDATA)
    DEALLOCATE (LLREORD)

    IF (NPRTRW > 1) THEN
      CALL DISSPEC0(MYPROC,MYSETV,1,0,NSPEC2G,INFD(MYSETW),&
       & NPOSSP,NPRTRW,ZSPBUFG)  
    ENDIF

! set-V procs (possibly receive and) split the spectral buffer

    ISPOFF=NPOSSP(MYSETW)-1

    CALL IOSPECA_SELECTF (NSPECACT_READ, INFD(MYSETW), IVSETOFF(MYSETV)+IFLDOFF(MYSETW), &
                        & ISPOFF, CLPREF, CLSUFF, ILEVG, ILEVL, ZSPBUFG,                 &
                        & PSPVOR=PSPVOR, PSPDIV=PSPDIV, PSPT=PSPT,     PSPGFL=PSPGFL,    &
                        & PSPSP=PSPSP,   PSPOR=PSPOR,   PSPSPD=PSPSPD, &
         &PSPSVD=PSPSVD, PSPNHX=PSPNHX, PSPUB=PSPUB,PSPVB=PSPVB)

    DEALLOCATE(ZSPBUFG)

  ENDIF

! set-V procs (possibly receive and) split the spectral buffer

  DO JSETW = 1, NPRTRW

    IF (JSETW /= MYSETW .AND. INFD(JSETW) > 0) THEN

! I receive from the others :

      ISPOFF=0
      ALLOCATE(ZSPBUFL(NSPEC2,INFD(JSETW)))
      CALL SET2PE(IPROC,0,0,JSETW,MYSETV)
      CALL DISSPEC0(IPROC,MYSETV,1,1,NSPEC2,INFD(JSETW),NPOSSP,&
       & NPRTRW,ZSPBUFL)  

      CALL IOSPECA_SELECTF (NSPECACT_READ, INFD(JSETW), IVSETOFF(MYSETV)+IFLDOFF(JSETW), &
                          & ISPOFF, CLPREF, CLSUFF, ILEVG, ILEVL, ZSPBUFL,               &
                          & PSPVOR=PSPVOR, PSPDIV=PSPDIV, PSPT=PSPT,     PSPGFL=PSPGFL,  &
                          & PSPSP=PSPSP,   PSPOR=PSPOR,   PSPSPD=PSPSPD, PSPSVD=PSPSVD, PSPNHX=PSPNHX)
   
      DEALLOCATE(ZSPBUFL)

    ENDIF

  ENDDO
  
! special treatment of Spectral GFL not read in initial file

  DO JGFL=1, YGFL%NUMFLDS
    IF (YGFLC(JGFL)%LSP) THEN
      IF ( YGFLC(JGFL)%NREQIN== -1) THEN
        DO JLEV=1,NFLEVL
          DO JSP=2,NSPEC2
            PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP) = 0._JPRB
          ENDDO  
          IF (MYSETW == 1) THEN
            PSPGFL(JLEV,1,YGFLC(JGFL)%MPSP)=YGFLC(JGFL)%REFVALI
          ELSE
            PSPGFL(JLEV,1,YGFLC(JGFL)%MPSP)=0._JPRB
          ENDIF
        ENDDO  
      ENDIF  
    ENDIF
  ENDDO

  DO JGFL=1, YGFL%NUMFLDS
    IF (YGFLC(JGFL)%LSP) THEN
      IF ( YGFLC(JGFL)%NREQIN== 0) THEN
        DO JLEV=1,NFLEVL
          DO JSP=1,NSPEC2
            PSPGFL(JLEV,JSP,YGFLC(JGFL)%MPSP) = 0._JPRB
          ENDDO 
        ENDDO  
      ENDIF  
    ENDIF
  ENDDO

! Release descriptors

  DEALLOCATE (CLPREF, CLSUFF, ILEVG, ILEVL, IVSET)
  DEALLOCATE (IFLDSCH, IVSETOFF)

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

! Compute Vorticity, Divergence & mean wind from geographical wind

  CALL IOSPECA_FINISH (NSPECACT_READ, &
                     & PSPVOR=PSPVOR, PSPDIV=PSPDIV, &
                     & PSPUB=PSPUB, PSPVB=PSPVB)

ENDIF ! (IFLDSPG > 0)

!       2.8 Close file and release descriptors

IF (LLISIO) THEN
  CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
ENDIF

! Initialize with artificial data

! This can never happen, suspeca is only called if N3DINI == 0 /MH
!!$IF (I3DINI /= 0) THEN
!!$  LLINOR=.FALSE.
!!$  IF (LELAM .OR. LNHDYN) THEN
!!$    CALL ABOR1('SUSPECA : MISSING CODE IN SUSPECG1')
!!$  ENDIF
!!$  CALL SUSPECG1(PSPVOR,PSPDIV,PSPT,PSPGFL,PSPSP,PSPOR,&
!!$   & LLINOR,LLSPOR)  
!!$ENDIF

IF (LHOOK) CALL DR_HOOK('SUSPECA',1,ZHOOK_HANDLE)

END SUBROUTINE SUSPECA
