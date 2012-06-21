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
!       F. Taillefer 11/01 : moving input grid dimensionning from parameter to namelist
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIL   , ONLY : NPOTYP   ,SLAPO    ,GLAPO    ,SLOPO    ,GLOPO    ,FACDI
USE YOMDIM   , ONLY : NDGLG    ,NDLON
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMOP    , ONLY : CNMCA
USE YOMCT0   , ONLY : CNMEXP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMLEG   , ONLY : RW       
USE YOMGEM   , ONLY : NLOEN    ,RMUCEN   ,RLOCEN   ,RSTRET   ,NSTTYP
USE YOMCST   , ONLY : RPI
USE YOMCLTC  , ONLY : NLONTC   ,NLATTC

IMPLICIT NONE

REAL(KIND=JPRB) :: ZS(NDGLG*NDLON),ZBO(NDGLG+1)
INTEGER(KIND=JPIM) :: IDATEF(11)

REAL(KIND=JPRB),ALLOCATABLE :: ZFLD(:,:), ZSLAC(:), ZSLOC(:,:), ZCLOC(:,:)
CHARACTER :: CLNOMF*12, CLNOMF2*16

!       INTLO : Nb of longitudes (input grid) +4 for interpolation
!       INTLA : Nb of latitudes (input grid) +4 when INTER2 or INTER3 are used (even NLATTC)
!                                           +2 when INTER4 or INTER5 (odd NLATTC)
INTEGER(KIND=JPIM) :: INTLO, INTLA

INTEGER(KIND=JPIM) :: ICO, ILEN, INBARI, INBARP, INDICE, &
 & INIMES, INIQ, INIV, INJQ, IPNIV, IREP, ITOGOS, &
 & JI, JJ, JL, IUNIT, IA1, IM1, IJ1, INPNPP  

REAL(KIND=JPRB) :: ZCONOJ, ZCONOR, ZLAPOD, ZLOPOD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "inter2.intfb.h"
#include "posnam.intfb.h"

#include "namcltc.h"

!-------------------------------------------------------------------------------
!     1. READ NAMELIST.
!        -------------

IF (LHOOK) CALL DR_HOOK('INCLITC',0,ZHOOK_HANDLE)
NLONTC=360
NLATTC=180

CALL POSNAM(NULNAM,'NAMCLTC')
READ (NULNAM,NAMCLTC)

WRITE(UNIT=NULOUT, &
 & FMT='(/,'' input BDAP grid : NLONTC = '',I4,''  NLATTC = '',I4)') &
 & NLONTC,NLATTC  

!-------------------------------------------------------------------------------
!     2. SET INITIAL VALUES.
!        ------------------

INTLO=NLONTC+4
INTLA=NLATTC+4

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
INJQ=NDGLG*INPNPP
INIQ=NDLON*INPNPP

!         Allocate temporary space

ALLOCATE ( ZFLD(INTLO,INTLA) )
ALLOCATE ( ZSLAC(NDGLG*INPNPP) )
ALLOCATE ( ZSLOC(NDLON*INPNPP,NDGLG) )
ALLOCATE ( ZCLOC(NDLON*INPNPP,NDGLG) )

!-------------------------------------------------------------------------------
!     3. OUTPUT FILE DEFINITION.
!        ----------------------

CALL FAITOU (IREP,IUNIT,.TRUE.,CLNOMF,'NEW',.TRUE.,.TRUE.,INIMES, &
 & INBARP,INBARI,CNMCA)  
CALL LFIMST (IREP,IUNIT,.FALSE.)
CALL FAUTIF (IREP,IUNIT,'ARPEGE SST')

!-------------------------------------------------------------------------------
!     4. DEFINITION OF THE SUBGRID.
!        -------------------------

!     ZBO = Sine of the boundary latitudes of the NDGLG boxes.

ZBO(1)=1.0_JPRB
DO JJ=1,NDGLG-1
  INDICE=MIN(JJ,NDGLG+1-JJ)
  ZBO(JJ+1)=ZBO(JJ)-RW(INDICE)*2.0_JPRB
ENDDO
ZBO(NDGLG+1)=-1.0_JPRB

!     ZSLAC = Sine of the latitudes of the subgrid.
!     ZSLOC = Sine of the longitudes of the subgrid.
!     ZCLOC = Cosine of the longitudes of the subgrid.

ITOGOS=0

ZCONOR=1.0_JPRB/REAL(INPNPP,JPRB)

DO JJ=1,NDGLG
  DO JL=1,INPNPP
    ZSLAC((JJ-1)*INPNPP+JL)=ZBO(JJ)+(ZBO(JJ+1)-ZBO(JJ))*(JL-0.5_JPRB)*ZCONOR
  ENDDO

  ITOGOS=ITOGOS+NLOEN(JJ)
  ZCONOJ=2.0_JPRB*RPI/REAL(NLOEN(JJ)*INPNPP,JPRB)

  DO JI=1,NLOEN(JJ)*INPNPP
    ZSLOC(JI,JJ)=SIN(ZCONOJ*(JI-REAL(1+INPNPP,JPRB)*0.5_JPRB))
    ZCLOC(JI,JJ)=COS(ZCONOJ*(JI-REAL(1+INPNPP,JPRB)*0.5_JPRB))
  ENDDO
ENDDO

!-------------------------------------------------------------------------------
!     5. INPUT FIELD INTERPOLATION.
!        -------------------------

!     5.1  Input file reading

OPEN(UNIT=3,FILE=CLNOMF2,FORM='UNFORMATTED')
READ(3) IA1,IM1,IJ1
READ(3) ((ZFLD(JI,JJ),JI=3,NLONTC+2),JJ=3,NLATTC+2)
CLOSE(3)

!     5.2  Horizontal interpolation (12 points)

ILEN=NDGLG*NDLON
IPNIV=1
CALL INTER2 (NDGLG,NDLON,INTLA,INTLO,IPNIV,INPNPP,ITOGOS,ICO, &
 & INJQ,INIQ,NLOEN(1),ILEN,ZS,ZFLD,ZSLAC,ZSLOC,ZCLOC)  

!     5.3  Deallocate temporary space

DEALLOCATE ( ZFLD )
DEALLOCATE ( ZSLAC )
DEALLOCATE ( ZSLOC )
DEALLOCATE ( ZCLOC )

!-------------------------------------------------------------------------------
!     6. OUTPUT FILE FILLING.
!        -------------------

!     6.1  Date control

WRITE(NULOUT,'(/,''  date of the model: '',I8,I8)') NINDAT,NSSSSS
WRITE(NULOUT,'(''  date of the data:  '',I4,I2.2,I2.2,//)') IA1,IM1,IJ1
IDATEF(1)= IA1
IDATEF(2)= IM1
IDATEF(3)= IJ1
IDATEF(4:5)=0
IDATEF(6)=1
IDATEF(7:11)=0
CALL FANDAR (IREP,IUNIT,IDATEF)

!     6.2  File writing

CALL FAIENC (IREP,IUNIT,'SURF',INIV,'SST.CLIM.',ZS,.FALSE.)

CALL FAIRME (IREP,IUNIT,'UNKNOWN')
WRITE(NULOUT,*) '    '

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INCLITC',1,ZHOOK_HANDLE)
END SUBROUTINE INCLITC
