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
!       INTER0 GEO923 INTER6

!     AUTHORS.
!     --------
!       F. TAILLEFER    JULY 99

!     MODIFICATIONS.
!     --------------
!       F. Taillefer 11/01 : moving input grid dimensionning from parameter to namelist
!       F. Taillefer 02/04 : changing INTER2 to INTER6 (use of land/sea mask)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDLON
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NINISH
USE YOMOP    , ONLY : CNMCA
USE YOMCT0   , ONLY : CNMEXP
USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
USE YOMGEM   , ONLY : NLOENG   ,RSTRET
USE YOMCLTC  , ONLY : NLONTC   ,NLATTC

IMPLICIT NONE

! JPBX/JPBY : number of extra longitudes/latitudes on each side of the data
!             grid required by interpolation (4 or 12 points -> 2/2)

INTEGER(KIND=JPIM) :: JPBX,JPBY
PARAMETER(JPBX=2,JPBY=2)

REAL(KIND=JPRB) :: ZS(NDGLG*NDLON),ZLS(NDGLG*NDLON)
REAL(KIND=JPRB) :: ZBO(NDGLG+1),ZLONG(NDGLG),ZMU(NDGLG*NDLON)

INTEGER(KIND=JPIM) :: IDATEF(11)

REAL(KIND=JPRB),ALLOCATABLE :: ZFLD(:,:),ZITM(:,:),ZSLA(:),ZSLO(:,:),ZCLO(:,:)

CHARACTER :: CLNOMF*12, CLNOMF2*16

INTEGER(KIND=JPIM) :: INTLO, INTLA

INTEGER(KIND=JPIM) :: ICO, ILEN, INBARI, INBARP, INIMES, INIQ, INIV, INJQ, &
 & IPNIV, IREP, ITOGOS, JI, JJ, IUNIT, IA1, IM1, IJ1, INPNPP  

REAL(KIND=JPRB) :: ZLIMASK, ZSEUIL, ZVALAND, ZVALMSK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "geo923.intfb.h"
#include "inter0.intfb.h"
#include "inter6.intfb.h"
#include "posnam.intfb.h"

#include "namcltc.h"

!-------------------------------------------------------------------------------
!     1. READ NAMELIST.
!        -------------

IF (LHOOK) CALL DR_HOOK('INCLITC',0,ZHOOK_HANDLE)
NLONTC=360
NLATTC=180

CALL POSNAM (NULNAM,'NAMCLTC')
READ (NULNAM,NAMCLTC)

WRITE (UNIT=NULOUT, &
 & FMT='(/,''  input BDAP grid : NLONTC = '',I4,''    NLATTC = '',I4)') &
 & NLONTC,NLATTC  

!-------------------------------------------------------------------------------
!     2. SET INITIAL VALUES.
!        ------------------

CALL INTER0 (NDGLG,NDLON,NLATTC,NLONTC,RSTRET,INPNPP)

INTLO=NLONTC+2*JPBX
INTLA=NLATTC+2*JPBY

IREP=0
INBARI=0
INIMES=1
INBARP=1
IUNIT=15
CLNOMF='ICMSH'//CNMEXP(1:4)//'SST'
CLNOMF2='ICMSH'//CNMEXP(1:4)//'INIT'

ILEN=NDGLG*NDLON
ICO=INPNPP*INPNPP
INJQ=NDGLG*INPNPP
INIQ=NDLON*INPNPP

!         Allocate temporary space

ALLOCATE ( ZFLD(INTLO,INTLA) )
ALLOCATE ( ZITM(INTLO,INTLA) )
ALLOCATE ( ZSLA(NDGLG*INPNPP) )
ALLOCATE ( ZSLO(NDLON*INPNPP,NDGLG) )
ALLOCATE ( ZCLO(NDLON*INPNPP,NDGLG) )

ZSEUIL=10000._JPRB
ZLIMASK=0.5_JPRB

!-------------------------------------------------------------------------------
!     3. OUTPUT GRID LAND/SEA MASK READING.
!        ---------------------------------

! This field is read in the ARPEGE initial conditions file (climatology)

CALL FAITOU (IREP,NINISH,.TRUE.,CLNOMF2,'UNKNOWN',.TRUE.,.TRUE., &
 & INIMES,INBARP,INBARI,'CADRE LECTURE   ')  
CALL LFIMST (IREP,NINISH,.FALSE.)
CALL FACILE (IREP,NINISH,'SURF',0,'IND.TERREMER',ZLS,.FALSE.)
CALL FAIRME (IREP,NINISH,'UNKNOWN')

ZLS(:)=1.0_JPRB-ZLS(:)

!-------------------------------------------------------------------------------
!     4. OUTPUT FILE DEFINITION.
!        ----------------------

CALL FAITOU (IREP,IUNIT,.TRUE.,CLNOMF,'NEW',.TRUE.,.TRUE.,INIMES, &
 & INBARP,INBARI,CNMCA)  
CALL LFIMST (IREP,IUNIT,.FALSE.)
CALL FAUTIF (IREP,IUNIT,'ARPEGE SST')

!-------------------------------------------------------------------------------
!     5. DEFINITION OF THE SUBGRID.
!        -------------------------

!     ZBO = Sine of the boundary latitudes of the NDGLG boxes.
!     ZSLA = Sine of the latitudes of the subgrid.
!     ZSLO = Sine of the longitudes of the subgrid.
!     ZCLO = Cosine of the longitudes of the subgrid.

ITOGOS=0
CALL GEO923 (INPNPP,ITOGOS,ZBO,ZLONG,ZMU,ZSLA,ZSLO,ZCLO)

!-------------------------------------------------------------------------------
!     6. INPUT FIELD INTERPOLATION.
!        -------------------------

!     6.1  Input file reading

OPEN(UNIT=3,FILE='sst.nesdis.bdap',FORM='UNFORMATTED')
READ(3) IA1,IM1,IJ1
READ(3) ((ZFLD(JI,JJ),JI=1+JPBX,NLONTC+JPBX),JJ=1+JPBY,NLATTC+JPBY)
CLOSE(3)

!     6.2  Input land/sea mask updating

ZITM(:,:)=1.0_JPRB
DO JJ = 1+JPBY,NLATTC+JPBY
  DO JI = 1+JPBX,NLONTC+JPBX
    IF ( ZFLD(JI,JJ) > ZSEUIL ) THEN
      ZITM(JI,JJ)=0.0_JPRB
    ELSE
      ZITM(JI,JJ)=1.0_JPRB
    ENDIF
  ENDDO
ENDDO

ZVALMSK=MINVAL(ZITM)
WRITE(NULOUT,*) '  '
IF ( ZVALMSK < ZLIMASK ) THEN
  WRITE(NULOUT,*) ' SST NESDIS fournie avec masque '
ELSE
  WRITE(NULOUT,*) ' SST NESDIS fournie sans masque '
ENDIF

!     6.3  Horizontal interpolation (12 or 4 points)

IPNIV=1
CALL INTER6 (NDGLG,NDLON,INTLA,INTLO,IPNIV,INPNPP,ITOGOS,ICO,INJQ,INIQ, &
 & NLOENG(1),ILEN,ZS,ZFLD,ZSLA,ZSLO,ZCLO,ZITM,ZLS,ZLIMASK)  

!     6.4  Deallocate temporary space

DEALLOCATE ( ZFLD )
DEALLOCATE ( ZSLA )
DEALLOCATE ( ZSLO )
DEALLOCATE ( ZCLO )

!-------------------------------------------------------------------------------
!     7. OUTPUT FILE FILLING.
!        -------------------

!     7.1  Date control

WRITE(NULOUT,'(/,''  date of the model: '',I8,I8)') NINDAT,NSSSSS
WRITE(NULOUT,'(''  date of the data:  '',I4,I2.2,I2.2,/)') IA1,IM1,IJ1
IDATEF(1)= IA1
IDATEF(2)= IM1
IDATEF(3)= IJ1
IDATEF(4)=0
IDATEF(5)=0
IDATEF(6)=1
IDATEF(7:11)=0
CALL FANDAR (IREP,IUNIT,IDATEF)

!     7.2  Field checking

! Find land values over sea and replace them by ZVALMSK
! Replace masked values by ZVALAND to allow packing

ICO=0
ILEN=0

ZSEUIL=350._JPRB

ZVALMSK=271.15_JPRB
ZVALAND=288.15_JPRB

DO JI = 1,ITOGOS
  IF ( ZLS(JI) < ZLIMASK ) THEN
    ICO=ICO+1
    ZS(JI)=ZVALAND
  ELSE
    IF ( ZS(JI) > ZSEUIL ) THEN
      ILEN=ILEN+1
      ZS(JI)=ZVALMSK
    ENDIF
  ENDIF
ENDDO
WRITE(NULOUT,*) ' resultat interpolation : '
WRITE(NULOUT,*) '    ',ICO,' points sur continent forces a 15 degres Celsius '
WRITE(NULOUT,*) '    ',ILEN,' points indefinis sur mer forces a -2 deg C '

!     7.3  File writing

CALL FAIENC (IREP,IUNIT,'SURF',INIV,'SST.CLIM.',ZS,.FALSE.)

CALL FAIRME (IREP,IUNIT,'UNKNOWN')
WRITE(NULOUT,*) '    '
WRITE(NULOUT,*) 'END of configuration 931 '
WRITE(NULOUT,*) '    '

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('INCLITC',1,ZHOOK_HANDLE)
END SUBROUTINE INCLITC
