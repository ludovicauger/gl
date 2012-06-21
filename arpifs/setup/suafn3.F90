SUBROUTINE SUAFN3


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOS3DF  ,JPOS2DF  ,JPOSPHY  ,JPOSSCVA ,JPOSVX2  ,JPOSFSU
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMAFN   , ONLY : CNZ      ,CNT      ,CNU      ,CNV      ,&
            &CNQ      ,CNR      ,CNVV     ,CNVOR    ,CNDIV    ,&
            &CNPSI    ,CNKHI    ,CNW      ,CNS      ,CNTH     ,&
            &CNTPW    ,CNCLF    ,CNWND    ,CNETH    ,CNABS    ,&
            &CNSTD    ,CNPV     ,CNWPV    ,CNSCVA   ,CNSHD    ,&
            &CNP      ,CNPD     ,CNVD     ,CNVW     ,&
            &CNUA1    ,CNUA2    ,CNUA3    ,CNSP     ,&
            &CNMSL    ,CNFIS    ,CNGM     ,CNFOL    ,CNSU1    ,&
            &CNSU2    ,CNSU3    ,CNSU4    ,CNSU5    ,CNWWS    ,&
            &CNLNSP   ,CNLSM    ,&
            &CNGFIS   ,CNST     ,CNDST    ,CNRDST   ,CNSSW    ,&
            &CNDSW    ,CNRDSW   ,CNCSSW   ,CNCDSW   ,CNSD     ,&
            &CNSR     ,CNBSR    ,CNAL     ,CNEMIS   ,CNSDOG   ,&
            &CNVEG    ,CNLAN    ,CNACOT   ,CNDPAT   ,CNIVEG   ,&
            &CNRSMIN  ,CNARG    ,CNSAB    ,CND2     ,CNLAI    ,&
            &CNHV     ,CNZ0H    ,CNIC     ,CNALSN   ,CNSNDE   ,&
            &CNPSRHU  ,CNPADOU  ,CNPADOV  ,CNPCAAG  ,CNPCAPG  ,&
            &CNPVX2   ,CNPFSU   ,&
            &CNBAAL   ,CNCLSP   ,&
            &CNCCP    ,CNCLSS   ,CNCCSF   ,CNCUSS   ,CNCVSS   ,&
            &CNCSSH   ,CNCSLH   ,CNCTSP   ,CNCTCC   ,CNCBLD   ,&
            &CNCSSR   ,CNCSMR   ,CNCSTR   ,CNCTSR   ,CNCTTR   ,CNCCCC   ,&
            &CNCHCC   ,CNCMCC   ,CNCLCC   ,CNCUGW   ,CNCVGW   ,&
            &CNCE     ,CNCS     ,CNCLHE   ,CNCLHS   ,CNCC     ,&
            &CNCWS    ,CNCSNS   ,CNCQTO   ,CNCTO3   ,CNCTME   ,&
            &CNCICE   ,CNCLI    ,CNCCVU   ,CNCCVV   ,CNCCVQ   ,&
            &CNCCVS   ,CNCTUQ   ,CNCTUS   ,CNCSOC   ,CNCTHC   ,&
            &CNCSOP   ,CNCTOP   ,CNCSOD   ,CNCTHD   ,CNCFON   ,&
            &CNCCHS   ,CNCEAS   ,CNCSRU   ,CNCDRU   ,CNCIRU   ,&
            &CNCTSOC  ,CNCTTHC  ,CNCCAPE  ,CNCMOCO  ,&
            &CNCETP   ,CNCTP    ,CNXTCC   ,CNX10U   ,CNX10V   ,&
            &CNX2T    ,CNX2SH   ,CNX2RH   ,CNXCCC   ,CNXHCC   ,&
            &CNXMCC   ,CNXLCC   ,CNXX2T   ,CNXN2T   ,CNXC     ,&
            &CNXCVU   ,CNXCVV   ,CNXCVQ   ,CNXCVS   ,CNXTUU   ,&
            &CNXTUV   ,CNXTUQ   ,CNXTUS   ,CNXGDU   ,CNXGDV   ,&
            &CNXLSP   ,CNXCP    ,CNXLSS   ,CNXCSF   ,CNXSSR   ,&
            &CNXSTR   ,CNXTSR   ,CNXTTR   ,CNFDSW   ,CNFSSW   ,&
            &CNX10FF  ,CNXCAPE  ,CNXMOCO  ,CNXPBLG  ,CNXGUST  ,&
            &CNXUGST  ,CNXVGST  ,&
            &CNO3MX   ,MNAM3DS  ,MNAM2DS  ,MNAMPDS  ,&
            &NBZ      ,NBT      ,NBU      ,NBV      ,&
            &NBQ      ,NBR      ,NBS      ,NBVV     ,NBVOR    ,&
            &NBDIV    ,NBTH     ,NBPSI    ,NBKHI    ,NBW      ,&
            &NBTPW    ,NBCLF    ,NBWND    ,NBETH    ,NBABS    ,&
            &NBSTD    ,NBSHD    ,NBPV     ,NBWPV    ,NBSCVA   ,&
            &NBP      ,NBPD     ,NBVD     ,NBVW     ,&
            &NBUA1    ,NBUA2    ,NBUA3    ,NBSP     ,&
            &NBMSL    ,NBFIS    ,NBGM     ,NBFOL    ,NBSU1    ,&
            &NBSU2    ,NBSU3    ,NBSU4    ,NBSU5    ,NBWWS    ,&
            &NBLNSP   ,NBLSM    ,&
            &NBGFIS   ,NBST     ,NBDST    ,NBRDST   ,NBSSW    ,&
            &NBDSW    ,NBRDSW   ,NBCSSW   ,NBCDSW   ,NBSD     ,&
            &NBSR     ,NBBSR    ,NBAL     ,NBEMIS   ,NBSDOG   ,&
            &NBVEG    ,NBLAN    ,NBACOT   ,NBDPAT   ,NBIVEG   ,&
            &NBRSMIN  ,NBARG    ,NBSAB    ,NBD2     ,NBLAI    ,&
            &NBHV     ,NBZ0H    ,NBIC     ,NBALSN   ,NBSNDE   ,&
            &NBPSRHU  ,NBPADOU  ,NBPADOV  ,NBPCAAG  ,NBPCAPG  ,&
            &NBVX2    ,NBFSU    ,&
            &NBBAAL   ,NBCLSP   ,&
            &NBCCP    ,NBCLSS   ,NBCCSF   ,NBCUSS   ,NBCVSS   ,&
            &NBCSSH   ,NBCSLH   ,NBCTSP   ,NBCTCC   ,NBCBLD   ,&
            &NBCSSR   ,NBCSMR   ,NBCSTR   ,NBCTSR   ,NBCTTR   ,NBCCCC   ,&
            &NBCHCC   ,NBCMCC   ,NBCLCC   ,NBCUGW   ,NBCVGW   ,&
            &NBCE     ,NBCS     ,NBCLHE   ,NBCLHS   ,NBCC     ,&
            &NBCWS    ,NBCSNS   ,NBCQTO   ,NBCTO3   ,NBCTME   ,&
            &NBCICE   ,NBCLI    ,NBCCVU   ,NBCCVV   ,NBCCVQ   ,&
            &NBCCVS   ,NBCTUQ   ,NBCTUS   ,NBCSOC   ,NBCTHC   ,&
            &NBCSOP   ,NBCTOP   ,NBCSOD   ,NBCTHD   ,NBCFON   ,&
            &NBCCHS   ,NBCEAS   ,NBCSRU   ,NBCDRU   ,NBCIRU   ,&
            &NBCTSOC  ,NBCTTHC  ,NBCCAPE  ,NBCMOCO  ,&
            &NBCETP   ,NBCTP    ,NBXTCC   ,NBX10U   ,NBX10V   ,&
            &NBX2T    ,NBX2SH   ,NBX2RH   ,NBXCCC   ,NBXHCC   ,&
            &NBXMCC   ,NBXLCC   ,NBXX2T   ,NBXN2T   ,NBXC     ,&
            &NBXCVU   ,NBXCVV   ,NBXCVQ   ,NBXCVS   ,NBXTUU   ,&
            &NBXTUV   ,NBXTUQ   ,NBXTUS   ,NBXGDU   ,NBXGDV   ,&
            &NBXLSP   ,NBXCP    ,NBXLSS   ,NBXCSF   ,NBXSSR   ,&
            &NBXSTR   ,NBXTSR   ,NBXTTR   ,NBFDSW   ,NBFSSW   ,&
            &NBX10FF  ,NBXCAPE  ,NBXMOCO  ,NBXPBLG  ,NBXGUST  ,&
            &NBXUGST  ,NBXVGST  ,&
            &NBO3MX

#ifdef DOC

!**** *SUAFN3*  - PRINT OUT ARPEGE FIELD DESCRIPTORS

!     PURPOSE.
!     --------
!        TO PRINT OUT ARPEGE FIELD DESCRIPTORS

!**   INTERFACE.
!     ----------
!       *CALL* *SUAFN3*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        See #include below.

!     METHOD.
!     -------
!        See documentation about FULL-POS.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-04-08 from SUAFN
!        D. Giard : 99-03-15 superficial frozen water
!        1999-04-19, J.M. Piriou: Moon radiation.
!        1999-10-12, K.YESSAD: additional cleaning:
!          - print all variables used at METEO-FRANCE (add missing prints)
!          - print variables in the same order as they are computed in
!            suafn1.f90 and suafn2.f90.
!      R. El Khatib : 00-03-22 Support for new phys. fields
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: I,J,JVAR


!     ------------------------------------------------------------------

!*       1. PRINT OUT DESCRIPTORS
!           ----------------------

WRITE(UNIT=NULOUT,FMT='('' MODULE YOMAFN'')')
WRITE(UNIT=NULOUT,FMT='(/,'' UPPER AIR FIELDS FROM DYNAMIC :'')')

I=JPOSSCVA
DO JVAR=1,I
  WRITE(UNIT=NULOUT,FMT=&
   &'(1X,A42,1X,I2,'' : CNSCVA = '',A12,4X,''   NBSCVA = '',I2)')&
   &'Passive scalar nr',JVAR,CNSCVA(JVAR),NBSCVA(JVAR)
ENDDO

WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNZ    = '',A12,4X,''   NBZ    = '',I2)')&
 &'Geopotential',CNZ,NBZ
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNT    = '',A12,4X,''   NBT    = '',I2)')&
 &'Temperature',CNT,NBT
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNU    = '',A12,4X,''   NBU    = '',I2)')&
 &'U-momentum of wind',CNU,NBU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNV    = '',A12,4X,''   NBV    = '',I2)')&
 &'V-momentum of wind',CNV,NBV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNQ    = '',A12,4X,''   NBQ    = '',I2)')&
 &'Specific humidity',CNQ,NBQ
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNR    = '',A12,4X,''   NBR    = '',I2)')&
 &'Relative humidity',CNR,NBR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNS    = '',A12,4X,''   NBS    = '',I2)')&
 &'atmospheric solid water',CNS,NBS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNVV   = '',A12,4X,''   NBVV   = '',I2)')&
 &'Vertical velocity',CNVV,NBVV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNVOR  = '',A12,4X,''   NBVOR  = '',I2)')&
 &'Vorticity',CNVOR,NBVOR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNDIV  = '',A12,4X,''   NBDIV  = '',I2)')&
 &'Divergence',CNDIV,NBDIV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNTH   = '',A12,4X,''   NBTH   = '',I2)')&
 &'Potential temperature',CNTH,NBTH
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPSI  = '',A12,4X,''   NBPSI  = '',I2)')&
 &'velocity potential',CNPSI,NBPSI
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNKHI  = '',A12,4X,''   NBKHI  = '',I2)')&
 &'Stream function',CNKHI,NBKHI
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNW    = '',A12,4X,''   NBW    = '',I2)')&
 &'atmospheric liquid water',CNW,NBW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNTPW  = '',A12,4X,''   NBTPW  = '',I2)')&
 &'theta prime w',CNTPW,NBTPW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLF  = '',A12,4X,''   NBCLF  = '',I2)')&
 &'cloud fraction',CNCLF,NBCLF
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNO3MX = '',A12,4X,''   NBO3MX = '',I2)')&
 &'ozone',CNO3MX,NBO3MX
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNWND  = '',A12,4X,''   NBWND  = '',I2)')&
 &'Wind velocity',CNWND,NBWND
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNETH  = '',A12,4X,''   NBETH  = '',I2)')&
 &'Equivalent potential temperature',CNETH,NBETH
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNABS  = '',A12,4X,''   NBABS  = '',I2)')&
 &'Absolute Vorticity',CNABS,NBABS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSTD  = '',A12,4X,''   NBSTD  = '',I2)')&
 &'Stretching Deformation',CNSTD,NBSTD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSHD  = '',A12,4X,''   NBSHD  = '',I2)')&
 &'Shearing Deformation',CNSHD,NBSHD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPV   = '',A12,4X,''   NBPV   = '',I2)')&
 &'Potential Vorticity',CNPV,NBPV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNWPV  = '',A12,4X,''   NBWPV  = '',I2)')&
 &'Wet Potential Vorticity',CNWPV,NBWPV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNP    = '',A12,4X,''   NBP    = '',I2)')&
 &'Pressure',CNP,NBP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPD   = '',A12,4X,''   NBPD   = '',I2)')&
 &'Rescaled Pressure Departure',CNPD,NBPD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNVD   = '',A12,4X,''   NBVD   = '',I2)')&
 &'Rescaled Pseudo Vertical Divergence',CNVD,NBVD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNVW   = '',A12,4X,''   NBVW   = '',I2)')&
 &'True Vertical NH Velocity',CNVW,NBVW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNUA1  = '',A12,4X,''   NBUA1  = '',I2)')&
 &'Free upper air field nr 1',CNUA1,NBUA1
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNUA2  = '',A12,4X,''   NBUA2  = '',I2)')&
 &'Free upper air field nr 2',CNUA2,NBUA2
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNUA3  = '',A12,4X,''   NBUA3  = '',I2)')&
 &'Free upper air field nr 3',CNUA3,NBUA3

WRITE(UNIT=NULOUT,FMT='(/,'' SURFACE FIELDS FROM DYNAMIC :'')')
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSP   = '',A16,''   NBSP   = '',I2)')&
 &'Surface pressure',CNSP,NBSP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNMSL  = '',A16,''   NBMSL  = '',I2)')&
 &'Mean sea level pressure',CNMSL,NBMSL
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNFIS  = '',A16,''   NBFIS  = '',I2)')&
 &'Spectral Surface geopotential',CNFIS,NBFIS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNGM   = '',A16,''   NBGM   = '',I2)')&
 &'Map factor',CNGM,NBGM
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNFOL  = '',A16,''   NBFOL  = '',I2)')&
 &'Tropopause Folding Indicator',CNFOL,NBFOL
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSU1  = '',A16,''   NBSU1  = '',I2)')&
 &'U-momentum of ICAO jet',CNSU1,NBSU1
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSU2  = '',A16,''   NBSU2  = '',I2)')&
 &'V-momentum of ICAO jet',CNSU2,NBSU2
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSU3  = '',A16,''   NBSU3  = '',I2)')&
 &'ICAO jet pressure',CNSU3,NBSU3
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSU4  = '',A16,''   NBSU4  = '',I2)')&
 &'ICAO Tropopause pressure',CNSU4,NBSU4
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSU5  = '',A16,''   NBSU5  = '',I2)')&
 &'ICAO Tropopause temperature',CNSU5,NBSU5
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNWWS  = '',A16,''   NBWWS  = '',I2)')&
 &'Surface NH Vertical Velocity',CNWWS,NBWWS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNLNSP = '',A16,''   NBLNSP = '',I2)')&
 &'Logarithm of Surface pressure',CNLNSP,NBLNSP

WRITE(UNIT=NULOUT,FMT='(/,'' SURFACE FIELDS FROM PHYSIC :'')')
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNLSM  = '',A16,''   NBLSM  = '',I2)')&
 &'Land/sea mask',CNLSM,NBLSM
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNGFIS = '',A16,''   NBGFIS = '',I2)')&
 &'OUTPUT Grid-point orography (times g)',CNGFIS,NBGFIS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNST   = '',A16,''   NBST   = '',I2)')&
 &'Surface temperature',CNST,NBST
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNDST  = '',A16,''   NBDST  = '',I2)')&
 &'Deep soil temperature',CNDST,NBDST
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNRDST = '',A16,''   NBRDST = '',I2)')&
 &'INTERPOLATED surface temperature',CNRDST,NBRDST
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSSW  = '',A16,''   NBSSW  = '',I2)')&
 &'Surface soil wetness',CNSSW,NBSSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNDSW  = '',A16,''   NBDSW  = '',I2)')&
 &'Deep soil wetness',CNDSW,NBDSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNRDSW = '',A16,''   NBRDSW = '',I2)')&
 &'Relaxation deep soil wetness',CNRDSW,NBRDSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSSW = '',A16,''   NBCSSW = '',I2)')&
 &'Clim. relative surface soil wetness',CNCSSW,NBCSSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCDSW = '',A16,''   NBCDSW = '',I2)')&
 &'Clim. relative deep soil wetness',CNCDSW,NBCDSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSD   = '',A16,''   NBSD   = '',I2)')&
 &'Snow depth',CNSD,NBSD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSR   = '',A16,''   NBSR   = '',I2)')&
 &'Surface roughness (times g)',CNSR,NBSR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNBSR  = '',A16,''   NBBSR  = '',I2)')&
 &'Roughness length of bare surface (times g)',CNBSR,NBBSR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNAL   = '',A16,''   NBAL   = '',I2)')&
 &'Albedo',CNAL,NBAL
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNEMIS = '',A16,''   NBEMIS = '',I2)')&
 &'Emissivity',CNEMIS,NBEMIS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSDOG = '',A16,''   NBSDOG = '',I2)')&
 &'Std. deviation of orography (times g)',CNSDOG,NBSDOG
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNVEG  = '',A16,''   NBVEG  = '',I2)')&
 &'percentage of vegetation',CNVEG,NBVEG
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNLAN  = '',A16,''   NBLAN  = '',I2)')&
 &'percentage of land',CNLAN,NBLAN
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNACOT = '',A16,''   NBACOT = '',I2)')&
 &'Anisotropy coeff. of topography',CNACOT,NBACOT
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNDPAT = '',A16,''   NBDPAT = '',I2)')&
 &'Direction of main axis of topography',CNDPAT,NBDPAT
! * ISBA fields 
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNIVEG = '',A16,''   NBIVEG = '',I2)')&
 &'Index of vegetation',CNIVEG,NBIVEG
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNRSMIN= '',A16,''   NBRSMIN= '',I2)')&
 &'Stomatal minimum resistance',CNRSMIN,NBRSMIN
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNARG  = '',A16,''   NBARG  = '',I2)')&
 &'Percentage of clay within soil',CNARG,NBARG
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSAB  = '',A16,''   NBSAB  = '',I2)')&
 &'Percentage of sand within soil',CNSAB,NBSAB
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CND2   = '',A16,''   NBD2   = '',I2)')&
 &'Soil depth',CND2,NBD2
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNLAI  = '',A16,''   NBLAI  = '',I2)')&
 &'Leaf area index',CNLAI,NBLAI
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNHV   = '',A16,''   NBHV   = '',I2)')&
 &'Resistance to evapotranspiration',CNHV,NBHV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNZ0H  = '',A16,''   NBZ0H  = '',I2)')&
 &'(Roughness length for heat)*g',CNZ0H,NBZ0H
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNIC   = '',A16,''   NBIC   = '',I2)')&
 &'Interception content',CNIC,NBIC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNALSN = '',A16,''   NBALSN = '',I2)')&
 &'Surface snow albedo',CNALSN,NBALSN
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNSNDE = '',A16,''   NBSNDE = '',I2)')&
 &'Surface snow density',CNSNDE,NBSNDE
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNBAAL = '',A16,''   NBBAAL = '',I2)')&
 &'Surface albedo for non snowed areas',CNBAAL,NBBAAL
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNFDSW = '',A16,''   NBFDSW = '',I2)')&
 &'Frozen deep soil wetness',CNFDSW,NBFDSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNFSSW = '',A16,''   NBFSSW = '',I2)')&
 &'Frozen superficial soil wetness',CNFSSW,NBFSSW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPSRHU= '',A16,''   NBPSRHU= '',I2)')&
 &'Surface relative moisture',CNPSRHU,NBPSRHU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPADOU= '',A16,''   NBPADOU= '',I2)')&
 &'U-momentum of vector anisotropy',CNPADOU,NBPADOU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPADOV= '',A16,''   NBPADOV= '',I2)')&
 &'V-momentum of vector anisotropy',CNPADOV,NBPADOV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPCAAG= '',A16,''   NBPCAAG= '',I2)')&
 &'Analysed RMS of geopotential (out of CANARI)',CNPCAAG,NBPCAAG
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNPCAPG= '',A16,''   NBPCAPG= '',I2)')&
 &'Forecasted RMS of geopotential (out of CANARI)',CNPCAPG,NBPCAPG
DO JVAR=1,JPOSVX2
  WRITE(UNIT=NULOUT,FMT=&
   &'(1X,A42,1X,I2,'' : CNPVX2 = '',A16,4X,''    NBVX2 = '',I2)')&
   &'Extra field nr',JVAR,CNPVX2(JVAR),NBVX2(JVAR)
ENDDO
DO JVAR=1,JPOSFSU
  WRITE(UNIT=NULOUT,FMT=&
   &'(1X,A42,1X,I2,'' : CNPFSU = '',A16,4X,''    NBFSU = '',I2)')&
   &'Free field nr',JVAR,CNPFSU(JVAR),NBFSU(JVAR)
ENDDO

WRITE(UNIT=NULOUT,FMT='(/,'' CUMULATED FLUXES :'')')
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLSP = '',A16,''   NBCLSP = '',I2)')&
 &'Large Scale Precipitation',CNCLSP,NBCLSP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCP  = '',A16,''   NBCCP  = '',I2)')&
 &'Convective precipitation',CNCCP,NBCCP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLSS = '',A16,''   NBCLSS = '',I2)')&
 &'Large Scale Snow fall',CNCLSS,NBCLSS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCSF = '',A16,''   NBCCSF = '',I2)')&
 &'Convective Snow Fall',CNCCSF,NBCCSF
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCUSS = '',A16,''   NBCUSS = '',I2)')&
 &'U-stress',CNCUSS,NBCUSS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCVSS = '',A16,''   NBCVSS = '',I2)')&
 &'V-stress',CNCVSS,NBCVSS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSSH = '',A16,''   NBCSSH = '',I2)')&
 &'Surface Sensible Heat Flux',CNCSSH,NBCSSH
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSLH = '',A16,''   NBCSLH = '',I2)')&
 &'Surface Latent Heat Flux',CNCSLH,NBCSLH
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTSP = '',A16,''   NBCTSP = '',I2)')&
 &'Tendency of Surface pressure',CNCTSP,NBCTSP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTCC = '',A16,''   NBCTCC = '',I2)')&
 &'Total Cloud cover',CNCTCC,NBCTCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCBLD = '',A16,''   NBCBLD = '',I2)')&
 &'Boundary Layer Dissipation',CNCBLD,NBCBLD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSSR = '',A16,''   NBCSSR = '',I2)')&
 &'Surface solar radiation',CNCSSR,NBCSSR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSTR = '',A16,''   NBCSTR = '',I2)')&
 &'Surface Thermal radiation',CNCSTR,NBCSTR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTSR = '',A16,''   NBCTSR = '',I2)')&
 &'Top Solar radiation',CNCTSR,NBCTSR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTTR = '',A16,''   NBCTTR = '',I2)')&
 &'Top Thermal radiation',CNCTTR,NBCTTR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCCC = '',A16,''   NBCCCC = '',I2)')&
 &'Convective Cloud Cover',CNCCCC,NBCCCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCHCC = '',A16,''   NBCHCC = '',I2)')&
 &'High Cloud Cover',CNCHCC,NBCHCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCMCC = '',A16,''   NBCMCC = '',I2)')&
 &'Medium Cloud Cover',CNCMCC,NBCMCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLCC = '',A16,''   NBCLCC = '',I2)')&
 &'Low Cloud Cover',CNCLCC,NBCLCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCUGW = '',A16,''   NBCUGW = '',I2)')&
 &'U-Gravity-Wave Stress',CNCUGW,NBCUGW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCVGW = '',A16,''   NBCVGW = '',I2)')&
 &'V-Gravity-Wave Stress',CNCVGW,NBCVGW
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCE   = '',A16,''   NBCE   = '',I2)')&
 &'Water Evaporation',CNCE,NBCE
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCS   = '',A16,''   NBCS   = '',I2)')&
 &'Snow Sublimation',CNCS,NBCS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLHE = '',A16,''   NBCLHE = '',I2)')&
 &'Latent Heat Evaporation',CNCLHE,NBCLHE
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLHS = '',A16,''   NBCLHS = '',I2)')&
 &'Latent Heat Sublimation',CNCLHS,NBCLHS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCC   = '',A16,''   NBCC   = '',I2)')&
 &'Cloudiness',CNCC,NBCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCWS  = '',A16,''   NBCWS  = '',I2)')&
 &'Soil Moisture',CNCWS,NBCWS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSNS = '',A16,''   NBCSNS = '',I2)')&
 &'Snow mass',CNCSNS,NBCSNS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCQTO = '',A16,''   NBCQTO = '',I2)')&
 &'Total precipitable water',CNCQTO,NBCQTO
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTO3 = '',A16,''   NBCTO3 = '',I2)')&
 &'Total Ozone',CNCTO3,NBCTO3
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTME = '',A16,''   NBCTME = '',I2)')&
 &'Top mesospheric enthalpy',CNCTME,NBCTME
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCICE = '',A16,''   NBCICE = '',I2)')&
 &'Solid specific moisture',CNCICE,NBCICE
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCLI  = '',A16,''   NBCLI  = '',I2)')&
 &'Liquid specific moisture',CNCLI,NBCLI
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCVU = '',A16,''   NBCCVU = '',I2)')&
 &'Contribution of Convection to U',CNCCVU,NBCCVU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCVV = '',A16,''   NBCCVV = '',I2)')&
 &'Contribution of Convection to V',CNCCVV,NBCCVV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCVQ = '',A16,''   NBCCVQ = '',I2)')&
 &'Contribution of Convection to Q',CNCCVQ,NBCCVQ
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCVS = '',A16,''   NBCCVS = '',I2)')&
 &'Contribution of Convection to Cp.T',CNCCVS,NBCCVS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTUQ = '',A16,''   NBCTUQ = '',I2)')&
 &'Contribution of Turbulence to Q',CNCTUQ,NBCTUQ
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTUS = '',A16,''   NBCTUS = '',I2)')&
 &'Contribution of Turbulence to Cp.T',CNCTUS,NBCTUS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSOC = '',A16,''   NBCSOC = '',I2)')&
 &'Clear sky shortwave radiative flux',CNCSOC,NBCSOC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTHC = '',A16,''   NBCTHC = '',I2)')&
 &'Clear sky longwave radiative flux',CNCTHC,NBCTHC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSOP = '',A16,''   NBCSOP = '',I2)')&
 &'Surface parallel solar flux',CNCSOP,NBCSOP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTOP = '',A16,''   NBCTOP = '',I2)')&
 &'Top parallel solar flux',CNCTOP,NBCTOP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSOD = '',A16,''   NBCSOD = '',I2)')&
 &'Surface down solar flux',CNCSOD,NBCSOD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTHD = '',A16,''   NBCTHD = '',I2)')&
 &'Surface down thermic flux',CNCTHD,NBCTHD
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCFON = '',A16,''   NBCFON = '',I2)')&
 &'melt snow',CNCFON,NBCFON
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCHS = '',A16,''   NBCCHS = '',I2)')&
 &'flux de chaleur dans le sol',CNCCHS,NBCCHS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCEAS = '',A16,''   NBCEAS = '',I2)')&
 &'flux d eau dans le sol',CNCEAS,NBCEAS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSRU = '',A16,''   NBCSRU = '',I2)')&
 &'Ruissellement du reservoir superficiel',CNCSRU,NBCSRU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCDRU = '',A16,''   NBCDRU = '',I2)')&
 &'Ruissellement du reservoir profond',CNCDRU,NBCDRU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCIRU = '',A16,''   NBCIRU = '',I2)')&
 &'Ruissellement du reservoir d interception',CNCIRU,NBCIRU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCETP = '',A16,''   NBCETP = '',I2)')&
 &'Evapotranspiration',CNCETP,NBCETP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTP  = '',A16,''   NBCTP  = '',I2)')&
 &'Transpiration',CNCTP,NBCTP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCSMR = '',A16,''   NBCSMR = '',I2)')&
 &'Surface downward moon radiation',CNCSMR,NBCSMR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTSOC= '',A16,''   NBCTSOC= '',I2)')&
 &'Top clear sky shortwave radiative flux',CNCTSOC,NBCTSOC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCTTHC= '',A16,''   NBCTTHC= '',I2)')&
 &'Top clear sky longwave radiative flux',CNCTTHC,NBCTTHC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCCAPE= '',A16,''   NBCCAPE= '',I2)')&
 &'CAPE out of the model',CNCCAPE,NBCCAPE
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNCMOCO= '',A16,''   NBCMOCO= '',I2)')&
 &'MOCON out of the model',CNCMOCO,NBCMOCO

WRITE(UNIT=NULOUT,FMT='(/,'' INSTANTANEOUS DIAGNOSTICS :'')')
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTCC = '',A16,''   NBXTCC = '',I2)')&
 &'Total Cloud cover',CNXTCC,NBXTCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNX10U = '',A16,''   NBX10U = '',I2)')&
 &'U-component of wind at 10 meters (pbl)',CNX10U,NBX10U
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNX10V = '',A16,''   NBX10V = '',I2)')&
 &'V-component of wind at 10 meters (pbl)',CNX10V,NBX10V
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNX2T  = '',A16,''   NBX2T  = '',I2)')&
 &'Temperature at 2 meters (pbl)',CNX2T,NBX2T
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNX2SH = '',A16,''   NBX2SH = '',I2)')&
 &'Specific Humidity at 2 meters (pbl)',CNX2SH,NBX2SH
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNX2RH = '',A16,''   NBX2RH = '',I2)')&
 &'Relative Humidity at 2 meters (pbl)',CNX2RH,NBX2RH
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCCC = '',A16,''   NBXCCC = '',I2)')&
 &'Convective Cloud Cover',CNXCCC,NBXCCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXHCC = '',A16,''   NBXHCC = '',I2)')&
 &'High Cloud Cover',CNXHCC,NBXHCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXMCC = '',A16,''   NBXMCC = '',I2)')&
 &'Medium Cloud Cover',CNXMCC,NBXMCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXLCC = '',A16,''   NBXLCC = '',I2)')&
 &'Low Cloud Cover',CNXLCC,NBXLCC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXX2T = '',A16,''   NBXX2T = '',I2)')&
 &'Maximum temperature at 2 meters',CNXX2T,NBXX2T
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXN2T = '',A16,''   NBXN2T = '',I2)')&
 &'Minimum temperature at 2 meters',CNXN2T,NBXN2T
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXC   = '',A16,''   NBXC   = '',I2)')&
 &'Cloudiness',CNXC,NBXC
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCVU = '',A16,''   NBXCVU = '',I2)')&
 &'Contribution of Convection to U',CNXCVU,NBXCVU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCVV = '',A16,''   NBXCVV = '',I2)')&
 &'Contribution of Convection to V',CNXCVV,NBXCVV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCVQ = '',A16,''   NBXCVQ = '',I2)')&
 &'Contribution of Convection to Q',CNXCVQ,NBXCVQ
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCVS = '',A16,''   NBXCVS = '',I2)')&
 &'Contribution of Convection to Cp.T',CNXCVS,NBXCVS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTUU = '',A16,''   NBXTUU = '',I2)')&
 &'Contribution of Turbulence to U',CNXTUU,NBXTUU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTUV = '',A16,''   NBXTUV = '',I2)')&
 &'Contribution of Turbulence to V',CNXTUV,NBXTUV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTUQ = '',A16,''   NBXTUQ = '',I2)')&
 &'Contribution of Turbulence to Q',CNXTUQ,NBXTUQ
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTUS = '',A16,''   NBXTUS = '',I2)')&
 &'Contribution of Turbulence to Cp.T',CNXTUS,NBXTUS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXGDU = '',A16,''   NBXGDU = '',I2)')&
 &'Contribution of Gravity Wave drag to U',CNXGDU,NBXGDU
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXGDV = '',A16,''   NBXGDV = '',I2)')&
 &'Contribution of Gravity Wave drag to V',CNXGDV,NBXGDV
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXLSP = '',A16,''   NBXLSP = '',I2)')&
 &'Large Scale Precipitation',CNXLSP,NBXLSP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCP  = '',A16,''   NBXCP  = '',I2)')&
 &'Convective precipitation',CNXCP,NBCCP
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXLSS = '',A16,''   NBXLSS = '',I2)')&
 &'Large Scale Snow fall',CNXLSS,NBXLSS
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCSF = '',A16,''   NBXCSF = '',I2)')&
 &'Convective Snow Fall',CNXCSF,NBXCSF
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXSSR = '',A16,''   NBXSSR = '',I2)')&
 &'Surface solar radiation',CNXSSR,NBXSSR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXSTR = '',A16,''   NBXSTR = '',I2)')&
 &'Surface Thermal radiation',CNXSTR,NBXSTR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTSR = '',A16,''   NBXTSR = '',I2)')&
 &'Top Solar radiation',CNXTSR,NBXTSR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXTTR = '',A16,''   NBXTTR = '',I2)')&
 &'Top Thermal radiation',CNXTTR,NBXTTR
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNX10FF= '',A16,''   NBX10FF= '',I2)')&
 &'10 meters wind',CNX10FF,NBX10FF
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXCAPE= '',A16,''   NBXCAPE= '',I2)')&
 &'CAPE out of the model',CNXCAPE,NBXCAPE
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXMOCO= '',A16,''   NBXMOCO= '',I2)')&
 &'MOCON out of the model',CNXMOCO,NBXMOCO
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXPBLG= '',A16,''   NBXPBLG= '',I2)')&
 &'Height (as a geopotential) of the PBL out of the model',CNXPBLG,NBXPBLG
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXGUST= '',A16,''   NBXGUST= '',I2)')&
 &'Gusts out of the model',CNXGUST,NBXGUST
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXUGST= '',A16,''   NBXUGST= '',I2)')&
 &'U-momentum of gusts out of the model',CNXUGST,NBXUGST
WRITE(UNIT=NULOUT,FMT=&
 &'(1X,A45,'' : CNXVGST= '',A16,''   NBXVGST= '',I2)')&
 &'V-momentum of gusts out of the model',CNXVGST,NBXVGST


WRITE(UNIT=NULOUT,FMT='(5('' ('',I5,'')''))')(MNAM3DS(J), J=1,JPOS3DF)
WRITE(UNIT=NULOUT,FMT='(4('' ('',I5,'')''))')(MNAM2DS(J),J=1,JPOS2DF)
WRITE(UNIT=NULOUT,FMT='(4('' ('',I5,'')''))')(MNAMPDS(J),J=1,JPOSPHY)

RETURN
END SUBROUTINE SUAFN3
