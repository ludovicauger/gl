      SUBROUTINE SUDIF


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMDIF   , ONLY : JPMAXFI  ,CFIELD   ,CXREF    ,NNIVO    ,
     &            NRETGP   ,NNORM    ,LEQUAL   ,LWIND
      USE YOMCT0B  , ONLY : LECMWF

#ifdef doc

!**** *SUDIF*   - Routine to initialize fields names

!     Purpose.
!     --------
!           Initialize common yomdif
!**   Interface.
!     ----------
!        *CALL* *SUDIF

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMDIF
!        COMMON YOMLUN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-11-13
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified : 93-01-12 : logical LEQUAL (Ryad El Khatib)
!        Modified : 94-03-22 : Condensation Fluxes (E.BAZILE)
!        Modified : 94-02-11 : Surface Fluxes (E.Bazile)
!        Modified : 93-08-18 : partial cloudiness and pbl temerature extrema
!        Modified : 94-06-06 : Cleaning (other cumulated fluxes on the surface)(
!        Modified : 94-10-07 : EB and DG (instantaneous surface fluxes)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
#include "namdif.h"
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values


      DO JJ=1,JPMAXFI
        CFIELD(JJ)='                '
        CXREF (JJ) = 'S'
        NNIVO (JJ)=-1
      ENDDO
      LEQUAL=.FALSE.
      LWIND=.TRUE.
      NNORM=1

!     CUMULATED FLUXES

      CFIELD( 1)='TENS.DMOG.ZONAL   '
      CFIELD( 2)='TENS.DMOG.MERIDIEN'
      CFIELD( 3)='FL.U  CONVEC    '
      CFIELD( 4)='FL.V  CONVEC    '
      CFIELD( 5)='FL.Q  CONVEC    '
      CFIELD( 6)='FL.CT CONVEC    '
      CFIELD( 7)='TENS.TURB.ZONAL '
      CFIELD( 8)='TENS.TURB.MERIDIEN'
      CFIELD( 9)='FL.Q  TURBUL   '
      CFIELD(10)='FL.CT TURBUL    '
      CFIELD(11)='PREC.EAU.CONVECTIVE'
      CFIELD(12)='PREC.EAU.GECHELLE'
      CFIELD(13)='PREC.NEI.CONVECTIVE'
      CFIELD(14)='PREC.NEI.GECHELLE'
      CFIELD(15)='FLU.RAY.SOLAIRE '
      CFIELD(16)='FLU.RAY.THERMIQUE'
      CFIELD(17)='CUMUL NEBUL     '
      CXREF (18)='ATMO'
      CFIELD(18)='NEBUL.TOTALE     '
      CXREF (19)='SURF'
      CFIELD(19)='CONTENU EAU     '
      CXREF (20)='SURF'
      CFIELD(20)='RESERV NEIGE    '
      CXREF (21)='ATMO'
      CFIELD(21)='HUMI TOTALE     '
      CXREF (22)='ATMO'
      CFIELD(22)='OZONE TOTALE    '
      CXREF (23)='SURF'
      CFIELD(23)='PRESSION SOL    '
      CXREF (24)='SURF'
      CFIELD(24)='CHAL LATENTE '
      CXREF (25)='SURF'
      CFIELD(25)='FLU.CHA.SENSIBLE'
      CXREF (26)='SURF'
      CFIELD(26)='DISSIP SURF     '
      CXREF (27)='TOP'
      CFIELD(27)='MESO ENTH       '
      CFIELD(28)='RAYT SOL CL     '
      CFIELD(29)='RAYT THER CL    '
      CXREF (30)='SURF'
      CFIELD(30)='RAYT DIR SUR    '
      CXREF (31)='TOP'
      CFIELD(31)='RAYT DIR SOM    '
      CXREF (32)='SURF'
      CFIELD(32)='RAYT DIFF DE    '
      CXREF (33)='SURF'
      CFIELD(33)='RAYT THER DE    '
      CXREF (34)='SURF'
      CFIELD(34)='FLU.LAT.MEVAP   '
      CXREF (35)='SURF'
      CFIELD(35)='FLU.LAT.MSUB    '
      CXREF (36)='SURF'
      CFIELD(36)='FLU.MEVAP.EAU   '
      CXREF (37)='SURF'
      CFIELD(37)='FLU.MSUBL.NEIGE '
      CXREF (38)='ATMO'
      CFIELD(38)='HUMI SOLIDE     '
      CXREF (39)='ATMO'
      CFIELD(39)='HUMI LIQUIDE    '
      CXREF (40)='ATMO'
      CFIELD(40)='NEBUL.CONVECTIVE'
      CXREF (41)='ATMO'
      CFIELD(41)='NEBUL.HAUTE     '
      CXREF (42)='ATMO'
      CFIELD(42)='NEBUL.MOYENNE   '
      CXREF (43)='ATMO'
      CFIELD(43)='NEBUL.BASSE     '
      CFIELD(44)='FL.COND.L.CONV  '
      CFIELD(45)='FL.COND.N.CONV  '
      CFIELD(46)='FL.COND.L.GECH  '
      CFIELD(47)='FL.COND.N.GECH  '
      CFIELD(48)='                '
      CFIELD(49)='                '
      CFIELD(50)='                '

!     INSTANTANEOUS FLUXES

      CFIELD(51)='FL.U ONDG.OR    '
      CFIELD(52)='FL.V ONDG.OR    '
      CFIELD(53)='FL.U  CONVEC    '
      CFIELD(54)='FL.V  CONVEC    '
      CFIELD(55)='FL.Q  CONVEC    '
      CFIELD(56)='FL.CT CONVEC    '
      CFIELD(57)='FL.U  TURBUL    '
      CFIELD(58)='FL.V  TURBUL    '
      CFIELD(59)='FL.Q  TURBUL    '
      CFIELD(60)='FL.CT TURBUL    '
      CFIELD(61)='PLUIE CONVEC    '
      CFIELD(62)='PLUIE STRATI    '
      CFIELD(63)='NEIGE CONVEC    '
      CFIELD(64)='NEIGE STRATI    '
      CFIELD(65)='RAYT.SOLAIRE    '
      CFIELD(66)='RAYT.TERREST    '
      CFIELD(67)='CUMUL NEBUL     '
      CXREF (68)='SURF'
      CFIELD(68)='NEBUL.TOTALE    '
      CXREF (69)='SURF'
      CFIELD(69)='TEMPE SURF      '
      CXREF (70)='SURF'
      CFIELD(70)='TEMPE PROF      '
      CXREF (71)='SURF'
      CFIELD(71)='RESER SURF      '
      CXREF (72)='SURF'
      CFIELD(72)='RESER PROF      '
      CXREF (73)='SURF'
      CFIELD(73)='NEIGE           '
      CXREF (74)='CLS'
      CFIELD(74)='VENT.ZONAL      '
      CXREF (75)='CLS'
      CFIELD(75)='VENT.MERIDIEN   '
      CXREF (76)='CLS'
      CFIELD(76)='TEMPERATURE     '
      CXREF (77)='CLS'
      CFIELD(77)='HUMI.SPECIFIQUE '
      CXREF (78)='CLS'
      CFIELD(78)='HUMI.RELATIVE   '
      CXREF (79)='SURF'
      CFIELD(79)='GEOP NIVBAS     '
      CXREF (80)='SURF'
      CFIELD(80)='U NIVBAS        '
      CXREF (81)='SURF'
      CFIELD(81)='V NIVBAS        '
      CXREF (82)='SURF'
      CFIELD(82)='T NIVBAS        '
      CXREF (83)='SURF'
      CFIELD(83)='Q NIVBAS        '
      CXREF (84)='CLS'
      CFIELD(84)='MINI.TEMPERATURE'
      CXREF (85)='CLS'
      CFIELD(85)='MAXI.TEMPERATURE'
      CXREF (86)='SURF'
      CFIELD(86)='NEBUL.CONVECTIVE'
      CXREF (87)='SURF'
      CFIELD(87)='NEBUL.HAUTE     '
      CXREF (88)='SURF'
      CFIELD(88)='NEBUL.MOYENNE   '
      CXREF (89)='SURF'
      CFIELD(89)='NEBUL.BASSE     '

!     OTHER CUMULATED FLUXES ON THE SURFACE

      CXREF(90)='SURF'
      CFIELD(90)='FONTE NEIGE     '
      CXREF(91)='SURF'
      CFIELD(91)='CHAL. DS SOL    '
      CXREF(92)='SURF'
      CFIELD(92)='EAU DANS SOL    '
      CXREF(93)='SURF'
      CFIELD(93)='RUISSELLEMENT   '
      CXREF(94)='PROF'
      CFIELD(94)='RUISSELLEMENT   '
      CXREF(95)='SURF'
      CFIELD(95)='EVAPOTRANSPIRATI'
      CXREF(96)='SURF'
      CFIELD(96)='TRANSPIRATION   '
      CXREF(97)='SURF'
      CFIELD(97)='RUISS. INTERCEPT'

!     OTHER INSTANTANEOUS FLUXES ON THE SURFACE

      CXREF (100)='SURF'
      CFIELD(100)='XFONTE NEIGE     '
      CXREF (101)='SURF'
      CFIELD(101)='XCHAL. DS SOL    '
      CXREF (102)='SURF'
      CFIELD(102)='XEAU DANS SOL    '
      CXREF (103)='SURF'
      CFIELD(103)='XFLU.MEVAP.EAU  '
      CXREF (104)='PROF'
      CFIELD(104)='XRUISSELLEMENT   '
      CXREF (105)='SURF'
      CFIELD(105)='XRUISSELLEMENT   '
      CXREF (106)='SURF'
      CFIELD(106)='XEVAPOTRANSPIRATI'
      CXREF (107)='SURF'
      CFIELD(107)='XTRANSPIRATION   '
      CXREF (108)='SURF'
      CFIELD(108)='XRUISS. INTERCEPT'

      NRETGP=1

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF


!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

      CALL POSNAM(NULNAM,'NAMDIF')
      READ(NULNAM,NAMDIF)
!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMDIF '')')
      WRITE(UNIT=NULOUT,FMT='('' LEQUAL = '',L2)') LEQUAL
      WRITE(NULOUT,*) 'LWIND=',LWIND,' NNORM=',NNORM

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUDIF

