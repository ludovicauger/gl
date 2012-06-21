SUBROUTINE INCLITC

!**** *INCLITC*

!     PURPOSE.
!     --------
!       Creation of an ARPEGE file containing the NESDIS sea surface temperature.

!**   INTERFACE.
!     ----------
!       CALL INCLITC

!     METHOD.
!     -------
!       The field is read on unit 3 (filled before from the BDAP).
!       It's interpolated on the gaussian grid.
!       Finally it's written on Arpege file unit 15.

!     EXTERNALS.
!     ----------
!       FAITOU FANDAR FAUTIF FACILE FAIENC FAIRME FACIES LFIMST
!       INTER2

!     AUTHORS.
!     --------
!       F. TAILLEFER    JULY 99

!     MODIFICATIONS.
!     --------------

!-------------------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,GLOPO    ,FACDI
USE YOMDIM   , ONLY : NDGL     ,NDLON
USE YOMLUN   , ONLY : NULOUT
USE YOMOP    , ONLY : CNMCA
USE YOMCT0   , ONLY : CNMEXP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMLEG   , ONLY : RW       ,RMU
USE YOMGEM   , ONLY : NLOEN    ,RMUCEN   ,RLOCEN   ,RSTRET   ,NSTTYP
USE YOMCST   , ONLY : RPI

IMPLICIT NONE

!     LOCAL INTEGER PARAMETERS
!      JPLAT : Number of latitudes of the Source grid.
!      JPLON : Number of longitudes of the Source grid.
!      JPINT : Number of longitudes +4 for interpolation
!      JPJNT : Number of latitudes +4 when INTER2 or INTER3 are used (even JPLAT)
!                                  +2 when INTER4 or INTER5 (odd JPLAT)
INTEGER_M :: JPINT, JPJNT, JPLAT, JPLON
PARAMETER (JPLAT=180,JPLON=360,JPINT=JPLON+4,JPJNT=JPLAT+4)

REAL_B :: ZS(NDGL*NDLON),ZBO(NDGL+1)
INTEGER_M :: IDATEF(11)

REAL_B,ALLOCATABLE :: ZFLD(:,:), ZSLAC(:), ZSLOC(:,:), ZCLOC(:,:)
CHARACTER CLNOMF*12, CLNOMF2*16

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICO, IINT, IJNT, ILEN, ILEN1, INBARI, INBARP, INDICE, &
           & INIMES, INIQ, INIV, INJQ, IPNIV, IREP, ITOGOS, &
           & JI, JJ, JJT, JL, IUNIT, IA1, IM1, IJ1, INPNPP, IJT

!     LOCAL REAL SCALARS
REAL_B :: ZCONOJ, ZCONOR, ZLAPOD, ZLOPOD

!-------------------------------------------------------------------------------
!     1. SET INITIAL VALUES.
!        ------------------

INPNPP=7

IREP=0
INBARI=0
INIMES=1
INBARP=1
IUNIT=15
CLNOMF='ICMSH'//CNMEXP(1:4)//'SST'
CLNOMF2='sst.nesdis.bdap'

ZLAPOD=ASIN(RMUCEN)
ZLOPOD=RLOCEN
SLAPO=SIN(ZLAPOD)
GLAPO=COS(ZLAPOD)
SLOPO=SIN(ZLOPOD)
GLOPO=COS(ZLOPOD)
FACDI=RSTRET
NPOTYP=NSTTYP

ICO=INPNPP*INPNPP
INJQ=NDGL*INPNPP
INIQ=NDLON*INPNPP

!         Allocate temporary space

ALLOCATE ( ZFLD(JPINT,JPJNT) )
ALLOCATE ( ZSLAC(NDGL*INPNPP) )
ALLOCATE ( ZSLOC(NDLON*INPNPP,NDGL) )
ALLOCATE ( ZCLOC(NDLON*INPNPP,NDGL) )

!-------------------------------------------------------------------------------
!     2. OUTPUT FILE DEFINITION.
!        ----------------------

CALL FAITOU (IREP,IUNIT,.TRUE.,CLNOMF,'NEW',.TRUE.,.TRUE.,INIMES, &
            &INBARP,INBARI,CNMCA)
CALL LFIMST (IREP,IUNIT,.FALSE.)
CALL FAUTIF (IREP,IUNIT,'ARPEGE SST')

!-------------------------------------------------------------------------------
!     3. DEFINITION OF THE SUBGRID.
!        -------------------------

!     ZBO = Sine of the boundary latitudes of the NDGL boxes.

ZBO(1)=_ONE_
DO JJ=1,NDGL-1
  INDICE=MIN(JJ,NDGL+1-JJ)
  ZBO(JJ+1)=ZBO(JJ)-RW(INDICE)*_TWO_
ENDDO
ZBO(NDGL+1)=-_ONE_

!     ZSLAC = Sine of the latitudes of the subgrid.
!     ZSLOC = Sine of the longitudes of the subgrid.
!     ZCLOC = Cosine of the longitudes of the subgrid.

ITOGOS=0

ZCONOR=_ONE_/REAL(INPNPP,JPRB)

DO JJ=1,NDGL
  DO JL=1,INPNPP
    ZSLAC((JJ-1)*INPNPP+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-_HALF_)*ZCONOR
  ENDDO

  ITOGOS=ITOGOS+NLOEN(JJ)
  ZCONOJ=_TWO_*RPI/REAL(NLOEN(JJ)*INPNPP,JPRB)

  DO JI=1,NLOEN(JJ)*INPNPP
    ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+INPNPP,JPRB)*_HALF_))
    ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+INPNPP,JPRB)*_HALF_))
  ENDDO
ENDDO

!-------------------------------------------------------------------------------
!     4. INPUT FIELD INTERPOLATION.
!        -------------------------

!     4.1  Input file reading

OPEN(UNIT=3,FILE=CLNOMF2,FORM='UNFORMATTED')
READ(3) IA1,IM1,IJ1
READ(3) ((ZFLD(JI,JJ),JI=3,JPLON+2),JJ=3,JPLAT+2)
CLOSE(3)

!     4.2  Horizontal interpolation (12 points)

ILEN=NDGL*NDLON
IINT=JPINT
IJNT=JPJNT
IPNIV=1
CALL INTER2 (NDGL,NDLON,IJNT,IINT,IPNIV,INPNPP,ITOGOS,ICO, &
            &INJQ,INIQ,NLOEN(1),ILEN,ZS,ZFLD,ZSLAC,ZSLOC,ZCLOC)

!     4.3  Deallocate temporary space

DEALLOCATE ( ZFLD )
DEALLOCATE ( ZSLAC )
DEALLOCATE ( ZSLOC )
DEALLOCATE ( ZCLOC )

!-------------------------------------------------------------------------------
!     5. OUTPUT FILE FILLING.
!        -------------------

!     5.1  Date control

WRITE(NULOUT,'(/,''  date of the model: '',I8,I8)') NINDAT,NSSSSS
WRITE(NULOUT,'(''  date of the data:  '',I4,I2.2,I2.2,//)') IA1,IM1,IJ1
IDATEF(1)= IA1
IDATEF(2)= IM1
IDATEF(3)= IJ1
IDATEF(4:5)=0
IDATEF(6)=1
IDATEF(7:11)=0
CALL FANDAR (IREP,IUNIT,IDATEF)

!     5.2  File writing

CALL FAIENC (IREP,IUNIT,'SURF',INIV,'SST.CLIM.',ZS,.FALSE.)

CALL FAIRME (IREP,IUNIT,'UNKNOWN')
WRITE(NULOUT,*) '    '

!-------------------------------------------------------------------------------
RETURN
END SUBROUTINE INCLITC
