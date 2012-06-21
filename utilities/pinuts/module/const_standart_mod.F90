MODULE CONSTANTES_STANDART 
  !
  ! Version 2006.0323 by JD GRIL
  !
#include "mykind.h"
  !
  USE PARKIND1 ,ONLY : JPIM, JPRB
  IMPLICIT NONE

  INTEGER(KIND=JPIM), PARAMETER, PUBLIC            :: LENCH = 16_JPIM,  &
       LENNF = 80_JPIM                  ,  &
       LENDD = 11_JPIM                  ,  &
       LENST = 14_JPIM                  ,  &
       LNSTR = 255_JPIM                 ,  &
#if defined ( HIGHRES )
       MXLAT = 1601_JPIM                ,  &
       MXLEV = 999_JPIM                 ,  &
       MXTRO = 800_JPIM                 ,  &
#else
       MXLAT = 646_JPIM                 ,  &
       MXLEV = 200_JPIM                 ,  &
       MXTRO = 215_JPIM                 ,  &
#endif                 
       OFCAS = 48_JPIM                  ,  &
       MXIND = MAX(2_JPIM*MXTRO+4_JPIM,(1_JPIM+MXLAT)/2_JPIM)

  REAL(KIND=JPRB), PARAMETER, PUBLIC               :: RA = 6371229._JPRB,  &
       PI     = 3.141592653589797_JPRB  ,  &  
       RTD    = 180.0_JPRB/PI           ,  &
       DTR    = PI/180.0_JPRB           ,  &
       RTG    = 200.0_JPRB/PI           ,  &
       GTR    = PI/200.0_JPRB           ,  &
       GTD    = 180.0_JPRB/200.0_JPRB   ,  &
       DTG    = 200.0_JPRB/180.0_JPRB   ,  &
       RG     = 9.80665_JPRB            ,  &
       GTM    = 1.0_JPRB/RG             ,  &
       MS2KT  = 3600._JPRB/1852._JPRB   ,  &
       KT2MS  = 1.0_JPRB/MS2KT          ,  &
       MS2KMH = 3600._JPRB/1000._JPRB   ,  &
       KMH2MS = 1.0_JPRB/MS2KMH         ,  &
       KM2KT  = KMH2MS*MS2KT            ,  &
       KT2KM  = 1.0_JPRB/KM2KT          ,  &
       TABSK  = 273.15_JPRB             ,  &
       TEMP1  = 0.622_JPRB              ,  &
       TEMP2  = 6.1070_JPRB             ,  &
       TEMP3  = 237.3_JPRB              ,  &
       TEMP4  = 7.5_JPRB 

  CHARACTER(LEN=*), PARAMETER , PUBLIC             :: CSTAR = "*",  &
       CINTR = "?"                      ,  &
       CZERO = "0"                      ,  &
       CNINE = "9"                      ,  &
       CSLAH = "/"                      ,  &
       CVIDE = ""                       ,  &
       CPITP = ".?."                    ,  &
       C5INT = "?????"                  ,  &
       C8INT = "????????"               ,  &
       CWNDU = "WIND"                   ,  &
       CWNDL = "wind"                   ,  &
       CVNTU = "VENT"                   ,  &
       CVNTL = "vent"                   ,  &
       CZONL = "ZONAL"                  ,  &
       CMER5 = "MERID"                  ,  &
       CMER8 = "MERIDIEN"               ,  &
       CPUDP = ".U."                    ,  &
       CPVDP = ".V."                    ,  &
       CVDIR = "V"                      ,  &
       CRADN = "R"                      ,  &
       CGRAD = "G"                      ,  &
       CDEGR = "D"                      ,  &
       CRAD3 = "Rad"                    ,  &
       CDEG3 = "Deg"                    ,  &
       CGRD3 = "Grd"                    ,  &
       CCADN = "CADRE.NEW"              ,  &
       CCADS = "CADRE.STANDARD"         ,  &
       CNEW  = "NEW_"                   ,  &
       CUNKW = "UNKNOWN"                ,  &
       CFORM = "FORMATTED"              ,  &
       C1YES = "Y"                      ,  &
       C1RNO = "N" 

CONTAINS

  REAL(KIND=JPRB) FUNCTION FPI(FACT,UN)

    ! This function return PI*FACT in unit choisen in
    ! Radians (default), Degrees, Grade.
    ! By default : FPI() return PI in radians.

    REAL(KIND=JPRB), OPTIONAL, INTENT(in)                    :: FACT
    CHARACTER(LEN=1_JPIM), OPTIONAL, INTENT(in)              :: UN

    REAL(KIND=JPRB)                                :: DFACT
    CHARACTER(LEN=1_JPIM)                          :: DUN

    IF (PRESENT(FACT)) THEN
       DFACT = FACT
    ELSE
       DFACT = 1.0_JPRB
    ENDIF
    IF (PRESENT(UN)) THEN
       DUN = UN       
    ELSE
       DUN = CRADN
    ENDIF

    SELECT CASE(DUN)
    CASE (CRADN)
       FPI = (ASIN(1.0_JPRB)*2.0_JPRB)*DFACT
    CASE (CDEGR)
       FPI = 180.0_JPRB*DFACT
    CASE (CGRAD)
       FPI = 200.0_JPRB*DFACT
    CASE default 
       WRITE(*,*) "ERROR in FPI function : UNIT PARAMETER, UN, is 'D' or 'R' (default) or 'G'"
       STOP
    END SELECT

  END FUNCTION FPI
END MODULE CONSTANTES_STANDART
