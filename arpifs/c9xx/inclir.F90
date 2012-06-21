SUBROUTINE INCLIR


#include "tsmbkind.h"

USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY    ,LIEEE
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,NFLEV    ,NSMAX
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NQUAD
USE YOMLEG   , ONLY : RMU
USE YOMGEM   , ONLY : NLOEN    ,NMEN     ,VALH     ,VBH      ,&
            &NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET   ,VP00

#ifdef DOC
!**** *INCLIR*

!     PURPOSE.
!     --------

!      Interpolation of aerosol fields

!**   INTERFACE.
!     ----------

!     CALL INCLIR

!     METHOD.
!     -------

!      The fields are read on unit 11 (ex 3)
!      They are interpolated on the gaussian grid.
!      Finally they are written on Arpege file unit 3 (ex 41 to 52)

!     EXTERNALS.
!     ----------

!     GEO923
!     INTER2
!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CHIEN

!     AUTHORS.
!     --------

!         M. DEQUE  AUG 94 .

!     MODIFICATIONS.
!     --------------
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 98-08-10 by K. YESSAD: partial removal of LRPOLE option.
!         - LRPOLE has been removed from YOMCT0 and 'CALL CHIEN'
!           (assumed to be F).
!         - Call to POLADD and write poles on FA files is still made.
!        Modified 00-09-12 by D. Giard : adapted to new 923, one month

#endif

IMPLICIT NONE

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPBX
INTEGER_M :: JPBY
INTEGER_M :: JPNCH

PARAMETER (JPBX=2,JPBY=2,JPNCH=4)

#ifdef DOC
!     JPBY : Extra-latitudes 
!          2 when INTER2 or INTER3 are used (even NDATY)
!          1 when INTER4 or INTER5 are used (odd  NDATY)
!     JPNCH: Number of fields to be processed.
#endif

REAL_B :: ZS(NDGL*NDLON,JPNCH)
REAL_B :: ZBO(NDGL+1),ZLONG(NDGL),ZMU(NDGL*NDLON),ZSLA(NDGL*NPINT)&
 &,ZSLO(NDLON*NPINT,NDGL),ZCLO(NDLON*NPINT,NDGL),ZZLA(NDATY),ZZLO(NDATX)
REAL_B,ALLOCATABLE :: ZFLD(:,:)

CHARACTER CLNOMC*16, CLNOMF*10, CLFORM*12

!     LOCAL INTEGER SCALARS
INTEGER_M :: IARI, IARP, ICO, IDATX, IDATY, IFLD, IINF, ILENE, ILENT,&
           & IMES, INIQ, INIV, INJQ, INUM, IREP, JF, J, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOSP, LLIMST, LLPOLE

!     LOCAL REAL SCALARS
REAL_B :: ZEPS, ZSCALE


!     ------------------------------------------------------------------
!*
!     1. SET INITIAL VALUES.
!        -------------------

ZEPS=1.E-10_JPRB
ZSCALE=100._JPRB

!     Grids.

ICO=NPINT*NPINT
INJQ=NDGL*NPINT
INIQ=NDLON*NPINT
ILENT=NDGL*NDLON
IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY

ILENE=0
CALL GEO923(NPINT,ILENE,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!     Arpege fields/files identifiers

INIV=0
LLCOSP=.FALSE.

INUM=3
IREP=0
IARI=0
IARP=1
CLNOMF='Const.Clim'
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.
IMES=1

IINF=0
LLPOLE=.TRUE.

!     Data type

IF (LIEEE) THEN
  CLFORM='UNFORMATTED'
  CALL ABOR1('INCLIR : INPUT FILES NOT YET READY !')
ELSE
  CLFORM='FORMATTED'
ENDIF

!     ------------------------------------------------------------------
!*
!     2. OPEN FILES.
!        -----------

!     Arpege file

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
           &IMES,IARP,IARI,CLNOMC)
CALL CHIEN(CLNOMC,NSTTYP,RMUCEN,RLOCEN,RSTRET,NSMAX,&
          &NDGL,NDLON,NLOEN,NMEN,RMU,NHTYP,NFLEV,VP00,VALH,VBH,&
          &NQUAD,IINF,NDGSA,NDGEN,ZEPS,LLPOLE,NULOUT)
IF (LLPOLE) CALL ABOR1(' CLIM. FILES MUST NOT HAVE POLES !')

!     Data


!     ------------------------------------------------------------------
!*
!     3. READ AND INTERPOLATE DATA.
!        --------------------------

!     Allocate temporary space

ALLOCATE ( ZFLD(IDATX,IDATY) )

!     Read file header

READ(11,9901) ZZLA
READ(11,9901) ZZLO

!     Loop on fields

DO JF=1,JPNCH

!     Read and scale data

  ZFLD(:,:)=_ZERO_
  DO JJ=JPBY+1,JPBY+NDATY
    READ (11,9902) (ZFLD(J,JJ),J=JPBX+1,JPBX+NDATX)
  ENDDO
  ZFLD(:,:)=ZFLD(:,:)/ZSCALE

!     Horizontal interpolation (12 points)

  IFLD=1
  CALL INTER2(NDGL,NDLON,IDATY,IDATX,IFLD,NPINT,ILENE,ICO,INJQ,INIQ,&
             &NLOEN(1),ILENT,ZS(1,JF),ZFLD,ZSLA,ZSLO,ZCLO)

ENDDO

!     Deallocate temporary space

DEALLOCATE ( ZFLD )

9901 FORMAT(5F15.4)
9902 FORMAT(12F6.2)

!     ------------------------------------------------------------------
!*
!     3. WRITE FIELDS.
!        -------------

!     Write fields

CALL FAIENC (IREP,INUM,'SURF',INIV,'AEROS.SEA   ',ZS(1,1),LLCOSP)
CALL FAIENC (IREP,INUM,'SURF',INIV,'AEROS.LAND  ',ZS(1,2),LLCOSP)
CALL FAIENC (IREP,INUM,'SURF',INIV,'AEROS.URBAN ',ZS(1,3),LLCOSP)
CALL FAIENC (IREP,INUM,'SURF',INIV,'AEROS.DESERT',ZS(1,4),LLCOSP)

!     Close Arpege file

CALL LFILAF (IREP,INUM,.TRUE.)
CALL FAIRME (IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE INCLIR
