SUBROUTINE WRPLPPG(CDCONF)

!**** *WRPLPPG*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS
!                  IN GRIB

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT, EITHER TO THE FDB OR TO A
!     FILE, THE PRESSURE LEVEL POST-PROCESSED FIELDS.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLPPG(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-06-20 (From WRPLPP)
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-10-20 M.Hamrud - Interface block for EXTGPF
!        Modified : 95-10-20 M.Hamrud (Merge with DM version)
!        Modified : 97-10-14 G.Mozdzynski (support mpi-io)
!        Modified : 99-05-07 D.Dent       (remove scaling for relative humidity)
!    R. El Khatib : 99-12-28 remove poles rows
!        Modified : 00-02-16 T.Stockdale  (seasonal stream in fdb)
!        Modified : 00-09-01 D.Dent: convert from MPE to MPL
!        Modified : 00-12-21 G.Mozdzynski: perform grib encoding in
!                                          parallel for NOUTTYPE=1
!    R. El Khatib : 00-11-03 Optional communications in extgpf
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NSTROUT  ,&
            &NFLDOUT  ,NOUTTYPE ,NPROCM   ,NUMLL    ,NPTRLL   ,&
            &NBSETLEV ,NBSETSP  ,NCOMBFLEN
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMMPI   , ONLY : MREALT
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CTYPE    ,NCONF    ,NPROC    ,NPRTRW   ,&
            &NSTEPINI ,LOBSC1
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NDLON    ,NFLEVG   ,NPROMA   ,&
            &NFGPUA   ,NG2D1    ,NSMAX    ,NSPEC2G  ,NSPEC2   ,&
            &LGPUA    ,LGPQ     ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LGPO3
USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPSP
USE YOMDYN   , ONLY : TSTEP
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPP ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,NSEC2GG  ,RSEC2    ,NTOTENS  ,&
            &NENSFNB  ,NGRBZ    ,NGRBT    ,NGRBQ    ,NGRBW    ,&
            &NGRBVO   ,NGRBD    ,NGRBR    ,NGRBCLWC ,NGRBCIWC ,&
            &NGRBCC   ,NGRBO3
USE YOMOP    , ONLY : CFNSH    ,CFNGG    ,CFNPL    ,LINC     ,&
            &NFDBREF  ,NLPATH
USE YOMPPC   , ONLY : M3DSPP   ,M3DGGP   ,NO3DSP   ,NOPLEV   ,NO3DGGP  ,LMSLP
USE YOMPPW   , ONLY : NG3D1P
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMCST   , ONLY : RDAY

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS


CHARACTER*1 CDCONF
CHARACTER*1 CLMODE
REAL_B,ALLOCATABLE :: ZFPDAT(:,:)
REAL_B,ALLOCATABLE :: ZREAL(:,:)
INTEGER_M :: IFLDPTU(NFGPUA)
INTEGER_M :: IGRIBIOGG(2,NFGPUA)
INTEGER_M :: IGRIBIOSH(4,NG3D1P*NFLEVG+NG2D1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBSET, IEND, IFPT, IGGMAX, IGRIBCD, II, IJUMP, ILEVEL, &
             &ILEVLC, ILOCLV, IPT,IPTA,IPTI,IPTL,IPTQ,IPTO3,&
             &ISHMAX, ISKIP, IST, J, JCODE, JF, JLEV, IFF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDIV, LLGEOP, LLMSLP, LLRHUM, LLSHUM, LLTEMP, LLVOR, LLVWND


#include "fcttim.h"

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------


!*       1.1 PREPARE FDB      

IF(NOUTTYPE == 2) THEN
  CALL PREPFDB
ENDIF
CLMODE='w'

!*       1.3   CHECK WHICH PARAMETRS REQUESTED.

LLMSLP = .FALSE.
LLVOR  = .FALSE.
LLDIV  = .FALSE.
LLTEMP = .FALSE.
LLGEOP = .FALSE.
LLVWND = .FALSE.
LLSHUM = .FALSE.
LLRHUM = .FALSE.
IF(LMSLP) LLMSLP = .TRUE.
DO J=1,NO3DSP
  IF(M3DSPP(J) == NGRBZ ) LLGEOP = .TRUE.
  IF(M3DSPP(J) == NGRBT ) LLTEMP = .TRUE.
  IF(M3DSPP(J) == NGRBQ ) LLSHUM = .TRUE.
  IF(M3DSPP(J) == NGRBW ) LLVWND = .TRUE.
  IF(M3DSPP(J) == NGRBVO) LLVOR  = .TRUE.
  IF(M3DSPP(J) == NGRBD ) LLDIV  = .TRUE.
  IF(M3DSPP(J) == NGRBR ) LLRHUM = .TRUE.
ENDDO
IF(LLSHUM.AND..NOT.LSPQ) THEN
  CALL ABOR1('WRPLPPG: LLSHUM=.TRUE.,LSPQ=.FALSE.')
ENDIF

!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------



! Build list of spectral fields to be output

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level (used in file name)
!   3 - bset to send this field
!   4 - local level for sending bset

ISHMAX = 0

!     GEOPOTENTIAL.

IF (LLGEOP) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBZ
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     TEMPERATURE.

IF (LLTEMP) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBT
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     SPECIFIC HUMIDITY.

IF (LLSHUM) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBQ
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     VERTICAL VELOCITY.

IF (LLVWND) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBW
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     VORTICITY.

IF (LLVOR) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBVO
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     DIVERGENCE.

IF (LLDIV) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBD
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     RELATIVE HUMIDITY.

IF (LLRHUM) THEN
  DO JLEV=1,NOPLEV
    ISHMAX = ISHMAX+1
    IGRIBIOSH(1,ISHMAX) = NGRBR
    IGRIBIOSH(2,ISHMAX) = JLEV
    IGRIBIOSH(3,ISHMAX) = NBSETLEV(JLEV)
    IGRIBIOSH(4,ISHMAX) = JLEV-NPTRLL(NBSETLEV(JLEV))+1
  ENDDO
ENDIF

!     SEA PRESSURE.

IF (LLMSLP) THEN
  ISHMAX = ISHMAX+1
  IGRIBIOSH(1,ISHMAX) = 151
  IGRIBIOSH(2,ISHMAX) = 1
  IGRIBIOSH(3,ISHMAX) = NBSETSP
  IGRIBIOSH(4,ISHMAX) = 1
ENDIF


IF(ISHMAX > 0) THEN
  IFF=0
  DO JF=1,ISHMAX
    IBSET  = IGRIBIOSH(3,JF)
    IF( IBSET == MYSETV )THEN
      IFF=IFF+1
    ENDIF
  ENDDO
  
  ALLOCATE(ZFPDAT(NSPEC2,IFF))

  IFF=0
  DO JF=1,ISHMAX
    IGRIBCD = IGRIBIOSH(1,JF)
    ILEVEL = IGRIBIOSH(2,JF)
    IBSET  = IGRIBIOSH(3,JF)
    ILOCLV = IGRIBIOSH(4,JF)

!    Fill send buffer

    IF( IBSET == MYSETV )THEN
      IFF=IFF+1
      IF    ( IGRIBCD == NGRBZ )THEN

!     GEOPOTENTIAL.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPAUX(ILOCLV,J,1)
        ENDDO
      ELSEIF( IGRIBCD == NGRBT )THEN

!     TEMPERATURE.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPT(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBQ )THEN
      
!     SPECIFIC HUMIDITY.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPQ(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBW )THEN

!     VERTICAL VELOCITY.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPAUX(ILOCLV,J,3)
        ENDDO
      ELSEIF( IGRIBCD == NGRBVO )THEN

!     VORTICITY.
        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPVOR(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBD )THEN

!     DIVERGENCE.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPDIV(ILOCLV,J)
        ENDDO
      ELSEIF( IGRIBCD == NGRBR )THEN

!     RELATIVE HUMIDITY.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPAUX(ILOCLV,J,2)
        ENDDO

      ELSEIF( IGRIBCD == 151 )THEN

!     SEA PRESSURE.

        DO J=1,NSPEC2
          ZFPDAT(J,IFF)=SPSP(J)
        ENDDO
      ELSE
        CALL ABOR1(' WRPLPP: SH INVALID IGRIBCD ')
      ENDIF
    ENDIF
  ENDDO

  CALL WROUTSPGB(ZFPDAT,ISHMAX,IGRIBIOSH,'p')
  DEALLOCATE(ZFPDAT)
ENDIF
!      -----------------------------------------------------------

!*       3.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

IF (LGPUA) THEN


!*       3.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT

  IFPT = 1

  IPTQ  = -99999
  IPTO3 = -99999
  IPTL  = -99999
  IPTI  = -99999
  IPTA  = -99999
  IPT = 1
  IF (LGPQ) THEN
    IPTQ = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPO3) THEN
    IPTO3 = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPL) THEN
    IPTL = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPI) THEN
    IPTI = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IF (LGPA) THEN
    IPTA = IPT
    IPT  = IPT+NOPLEV
  ENDIF
  IGGMAX = 0
  DO JCODE=1,NO3DGGP
    IGRIBCD = M3DGGP(JCODE)
    IF    (IGRIBCD == NGRBQ  ) THEN
      IPT = IPTQ-1
    ELSEIF(IGRIBCD == NGRBO3  ) THEN
      IPT = IPTO3-1
    ELSEIF(IGRIBCD == NGRBCLWC) THEN
      IPT = IPTL-1
    ELSEIF(IGRIBCD == NGRBCIWC) THEN
      IPT = IPTI-1
    ELSEIF(IGRIBCD == NGRBCC  ) THEN
      IPT = IPTA-1
    ELSE
      WRITE(NULOUT,'('' WRPLPPG - GRIB CODE UNKNOWN '')')
      WRITE(NULOUT,'('' GRIB CODE = '',I3.3)') IGRIBCD
      CALL ABOR1('WRPLPPG - GRIB CODE UNKNOWN ')
    ENDIF
    DO JLEV=1,NOPLEV
      IGGMAX = IGGMAX+1
      IPT    = IPT+1
      IFLDPTU(IGGMAX) = IPT
      IGRIBIOGG(1,IGGMAX) = IGRIBCD 
      IGRIBIOGG(2,IGGMAX) = JLEV
    ENDDO
  ENDDO

  IJUMP    = MIN(NGPTOT,NPROMA)
  ALLOCATE(ZREAL(NGPTOT,IGGMAX))



  DO JF=1,IGGMAX
    IGRIBCD = IGRIBIOGG(1,JF)
    II=0
    DO IST=1,NGPTOT,IJUMP
      IEND  = MIN(IST+IJUMP-1,NGPTOT)
      ISKIP = IEND-IST+1
      DO J=IST,IEND
!mf This needs changing. Gridpoint buffers should be accessed using SC2RDG.
        ZREAL(J,JF) = GAUXBUF%GPBUF(II*IJUMP+(IFLDPTU(JF)-1)*ISKIP+J-IST+1)
      ENDDO
      II = II+GAUXBUF%IFIELDS
    ENDDO
  ENDDO

! For those grid point fields my processor is assigned to output,
! gather the field from all the processors, and then output.

!*       5.3   WRITE FIELDS

  CALL WROUTGPGB(ZREAL,NGPTOT,NGPTOTG,NGPTOTMX,IGGMAX,IGRIBIOGG,'p',CLMODE)
  DEALLOCATE(ZREAL)

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRPLPPG
