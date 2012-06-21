SUBROUTINE EINCLIR


#include "tsmbkind.h"

USE YEMGEO   , ONLY : EDELX    ,EDELY
USE YOMCLI   , ONLY : NPINT    ,NDATX    ,NDATY    ,LIEEE
USE YOMDIM   , ONLY : NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,NDGL     ,NDLON
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *EINCLIR*

!     PURPOSE.
!     --------

!      Interpolation of aerosol fields

!**   INTERFACE.
!     ----------

!     CALL EINCLIR

!     METHOD.
!     -------

!      The fields are read on unit 11 (ex 3)
!      They are interpolated on the gaussian grid.
!      Finally they are written on Arpege file unit 3 (ex 41 to 52)

!     EXTERNALS.
!     ----------

!     EGEO923
!     EINTER2
!     EBICLI
!     FA-LFI package (FAITOU,FACILE,FAIENC,LFILAF,FAIRME)
!     CCHIEN

!     AUTHORS.
!     --------

!         D. GIARD SEP 00 FROM INCLIR.

!     MODIFICATIONS.
!     --------------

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

REAL_B :: ZS(NDGL*NDLON,JPNCH),ZZLA(NDATY),ZZLO(NDATX)
REAL_B,ALLOCATABLE :: ZFLD(:,:),ZRES(:)

INTEGER_M :: INIV(JPNCH)
LOGICAL LLBIP(JPNCH),LLWRI(JPNCH)
CHARACTER CLPRE(JPNCH)*8,CLSUF(JPNCH)*12
CHARACTER CLNOMC*16, CLNOMF*10, CLFORM*12

!     LOCAL INTEGER SCALARS
INTEGER_M :: IARI, IARP, ICO, IDATX, IDATY, IFLD, IINF,&
            &IMES, INUM, IREP, ITFING, IXFING, IYFING, J, JF, JJ

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLIMST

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
IDATX=NDATX+2*JPBX
IDATY=NDATY+2*JPBY
IXFING=NDLUX-NDLUN+1
IYFING=NDGUX-NDGUN+1
ITFING=IXFING*IYFING

CALL EGEO923

!     Aladin fields/files identifiers

DO J=1,JPNCH
  INIV(J) =0
  LLBIP(J)=.TRUE.
  LLWRI(J)=.TRUE.
  CLPRE(J)='SURF'
ENDDO
CLSUF(1)='AEROS.SEA   '
CLSUF(2)='AEROS.LAND  '
CLSUF(3)='AEROS.URBAN '
CLSUF(4)='AEROS.DESERT'

INUM=3
IREP=0
IARI=0
IARP=1
CLNOMF='Const.Clim'
CLNOMC='Const.Clim.Surfa'
LLIMST=.TRUE.
IMES=1

IINF=0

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

!     Aladin file

CALL FAITOU(IREP,INUM,.TRUE.,CLNOMF,'OLD',.TRUE.,LLIMST,&
           &IMES,IARP,IARI,CLNOMC)
CALL CCHIEN(CLNOMC,INUM,IINF)

!     Data

!     ------------------------------------------------------------------
!*
!     3. READ AND INTERPOLATE DATA.
!        --------------------------

!     Allocate temporary space

ALLOCATE ( ZFLD(IDATX,IDATY) )
ALLOCATE ( ZRES(ITFING) )

!     Read file header

READ(11,9901) ZZLA
READ(11,9901) ZZLO

!     Loop on fields

DO JF=1,JPNCH

  ZFLD(:,:)=_ZERO_
  ZRES(:)=_ZERO_

!     Read data

  DO JJ=JPBY+1,JPBY+NDATY
    READ (11,9902) (ZFLD(J,JJ),J=JPBX+1,JPBX+NDATX)
  ENDDO

!     Horizontal interpolation (12 points)

  IFLD=1
  CALL EINTER2(ZFLD,IDATY,IDATX,IFLD,ZRES,IYFING,IXFING,ITFING,&
              &EDELX,EDELY,NPINT,ICO,NULOUT)

!     Copy and scale interpolated data

  DO J=1,ITFING
    ZS(J,JF)=ZRES(J)/ZSCALE
  ENDDO

ENDDO

!     Deallocate temporary space

DEALLOCATE ( ZRES )
DEALLOCATE ( ZFLD )

9901 FORMAT(5F15.4)
9902 FORMAT(12F6.2)

!     ------------------------------------------------------------------
!*
!     4. WRITE FIELDS.
!        -------------

!     Biperiodize and write fields

IFLD=JPNCH
CALL EBICLI(IFLD,INIV,CLPRE,CLSUF,INUM,ZS,LLBIP,LLWRI)

!     Close Aladin file

CALL LFILAF (IREP,INUM,.TRUE.)
CALL FAIRME (IREP,INUM,'KEEP')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EINCLIR
