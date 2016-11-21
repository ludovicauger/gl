! ======== ========= ========= ========= ========= ========= ========= ========= ========= =========
! Module name       : bator_DateTime_mod
! Creation date     : 01/07/2005
! actual version    : 1.0
! Author            : Frank GUILLAUME - CNRM/GMAP/OBS
! Description       : time management module based on Julian day. 
! -------- --------- --------- --------- --------- --------- --------- --------- --------- ---------
! History           |     0.1 | first draft
!                   |     1.0 | adaptation for Bator uses
!                   |     1.1 | add Diff_Date
!                   |     1.2 | add Add_BigDate (for netcdf files)
! ======== ========= ========= ========= ========= ========= ========= ========= ========= =========

MODULE bator_datetime_mod

USE PARKIND1, ONLY     : jprd,jpib
!USE BATOR_MODULE, ONLY : batout
USE YOMHOOK , ONLY     : lhook, Dr_Hook

IMPLICIT NONE
PRIVATE

PUBLIC :: New_DateFromArray, Return_DateArray, Add_Date, Add_BigDate, Diff_Date
PUBLIC :: TDate

! Definition du type utilisateur Date et declarations 
! --------------------------------------------------------------------------------------------------

INTEGER,PARAMETER      :: Big     = SELECTED_INT_KIND(13)
INTEGER(Big),PARAMETER :: JoToMs  = 86400_Big

INTEGER,PARAMETER      :: AnMin   = 1583                 ! Annee minimale (>1582).
INTEGER(Big),PARAMETER :: DatMin  = 198654249600_Big     ! Date minimale en s
INTEGER,PARAMETER      :: AnMax   = 9999                 ! Annee maximale (<10000)
INTEGER(Big),PARAMETER :: DatMax  = 464269103999_Big     ! Date Maximale en s

TYPE TDate                                               ! objet date
  PRIVATE
  INTEGER(Big)         :: DateInSeconds= DatMin          ! date et heure en secondes
END TYPE TDate


! Declarations des interfaces pour les fonctions et procedures
! --------------------------------------------------------------------------------------------------

INTERFACE Print_Date
  MODULE PROCEDURE PrintDate
END INTERFACE
INTERFACE DateVerify
  MODULE PROCEDURE DateTabVerify,DateTDateVerify
END INTERFACE
CONTAINS

! Fonctions d'initialisation d'un objet date
! --------------------------------------------------------------------------------------------------

FUNCTION New_DateFromArray(date)
TYPE(TDate)                      :: New_DateFromArray
INTEGER,DIMENSION(6),INTENT(IN)  :: date
REAL(KIND=jprd)                  :: zhook_handle

IF (lhook) CALL dr_hook('New_DateFromArray',0,zhook_handle)

IF (DateVerify(date)) THEN
  New_DateFromArray = TDate(DateToSeconds(DateToJulien(date),HeureToSeconds(date)))
ELSE
  New_DateFromArray = TDate(DatMax - JoToMs)
ENDIF

IF (lhook) CALL dr_hook('New_DateFromArray',1,zhook_handle)

END FUNCTION


! Conversion de YYYYMMDD en jour julien
! --------------------------------------------------------------------------------------------------

FUNCTION DateToJulien(date)
INTEGER                         :: DateToJulien
INTEGER,DIMENSION(6),INTENT(IN) :: date
INTEGER                         :: AA,MM,JJ,CC
REAL(KIND=jprd)                 :: zhook_handle

IF (lhook) CALL dr_hook('DateToJulien',0,zhook_handle)

IF (date(2) < 3) THEN
  AA = date(1) - 1
  MM = date(2) + 12
ELSE
  AA = date(1) 
  MM = date(2)
ENDIF

JJ = date(3)
CC = AA / 100

DateToJulien = ((AA+4716)*36525)/100 + ((MM+1)*306001)/10000 + JJ + 2 - CC + CC/4 - 1524

IF (lhook) CALL dr_hook('DateToJulien',1,zhook_handle)

END FUNCTION


! Conversion hhmmss en secondes
! --------------------------------------------------------------------------------------------------

FUNCTION HeureToSeconds(date)
INTEGER                         :: HeureToSeconds
INTEGER,DIMENSION(6),INTENT(IN) :: date
REAL(KIND=jprd)                 :: zhook_handle

IF (lhook) CALL dr_hook('HeureToSeconds',0,zhook_handle)

HeureToSeconds = date(4) * 3600 + date(5) * 60 + date(6)

IF (lhook) CALL dr_hook('HeureToSeconds',1,zhook_handle)

END FUNCTION


! Conversion YYYYMMDDhhmmss en secondes
! --------------------------------------------------------------------------------------------------

FUNCTION DateToSeconds(jj,hh)
INTEGER(Big)       :: DateToSeconds
INTEGER,INTENT(IN) :: jj,hh
REAL(KIND=jprd)    :: zhook_handle

IF (lhook) CALL dr_hook('DateToSeconds',0,zhook_handle)

DateToSeconds = jj * JoToMs + hh

IF (lhook) CALL dr_hook('DateToSeconds',1,zhook_handle)

END FUNCTION


! Annee bissextile ou non
! --------------------------------------------------------------------------------------------------

FUNCTION IsBissextile(an)
INTEGER             :: IsBissextile
INTEGER, INTENT(IN) :: an
REAL(KIND=jprd)     :: zhook_handle

IF (lhook) CALL dr_hook('IsBissextile',0,zhook_handle)

IF (MODULO(an,400) == 0 .OR. MODULO(an,4) == 0 .AND. MODULO(an,100) /= 0) THEN
  IsBissextile = 1
ELSE
  IsBissextile = 0
ENDIF

IF (lhook) CALL dr_hook('IsBissextile',1,zhook_handle)

END FUNCTION IsBissextile


! Determine si un entier se situe dans un intervalle donne
! --------------------------------------------------------------------------------------------------

FUNCTION IsInIntervalle(x,BorneInf,BorneSup)
LOGICAL            :: IsInIntervalle
INTEGER,INTENT(IN) :: x, BorneInf, BorneSup
REAL(KIND=jprd)    :: zhook_handle

IF (lhook) CALL dr_hook('IsInIntervalle',0,zhook_handle)

IF (x<BorneInf .OR. x>BorneSup) THEN
  IsInIntervalle = .FALSE.
ELSE 
  IsInIntervalle = .TRUE.
END IF

IF (lhook) CALL dr_hook('IsInIntervalle',1,zhook_handle)

END FUNCTION IsInIntervalle


! Renvoie le nombre de jour dans le mois
! --------------------------------------------------------------------------------------------------

FUNCTION NbreJourMois(mo,an)
INTEGER             :: NbreJourMois
INTEGER, INTENT(IN) :: mo,an
REAL(KIND=jprd)     :: zhook_handle

IF (lhook) CALL dr_hook('NbreJourMois',0,zhook_handle)

SELECT CASE (mo)
CASE (1,3,5,7,8,10,12)
  NbreJourMois = 31
CASE (2)
  NbreJourMois = 28 + IsBissextile(an)
CASE DEFAULT
  NbreJourMois = 30
END SELECT

IF (lhook) CALL dr_hook('NbreJourMois',1,zhook_handle)

END FUNCTION


! Verifie la validite d'une date (sous forme d'un tableau)
! --------------------------------------------------------------------------------------------------

FUNCTION DateTabVerify(date)
LOGICAL                         :: DateTabVerify
INTEGER,DIMENSION(6),INTENT(IN) :: date
INTEGER                         :: jo,mo,an,he,mi,se
REAL(KIND=jprd)                 :: zhook_handle

IF (lhook) CALL dr_hook('DateTabVerify',0,zhook_handle)

jo = date(3)
mo = date(2)
an = date(1)
he = date(4)
mi = date(5)
se = date(6)

DateTabVerify = YearVerify(an)  .AND. MonthVerify(mo)  .AND. DayVerify(jo,mo,an) .AND. &
                HourVerify(he)  .AND. MinSecVerify(mi) .AND. MinSecVerify(se)

IF (lhook) CALL dr_hook('DateTabVerify',1,zhook_handle)

END FUNCTION

    
! Verifie la validite d'une date (sous forme d'un TDate)
! --------------------------------------------------------------------------------------------------

FUNCTION DateTDateVerify(date)
LOGICAL                ::DateTDateVerify
TYPE(TDate),INTENT(IN) :: date
REAL(KIND=jprd)        :: zhook_handle

IF (lhook) CALL dr_hook('DateTDateVerify',0,zhook_handle)

IF (date%DateInSeconds >= DatMin .AND. date%DateInSeconds <= DatMax) THEN
  DateTDateVerify = .TRUE.
ELSE
  DateTDateVerify = .FALSE.
ENDIF

IF (lhook) CALL dr_hook('DateTDateVerify',1,zhook_handle)

END FUNCTION


! Fonctions verifiant la validite d'une date element par element
! --------------------------------------------------------------------------------------------------

FUNCTION YearVerify(an)
LOGICAL            :: YearVerify
INTEGER,INTENT(IN) :: an
REAL(KIND=jprd)    :: zhook_handle

IF (lhook) CALL dr_hook('YearVerify',0,zhook_handle)

YearVerify = IsInIntervalle(an,AnMin,AnMax)

IF (lhook) CALL dr_hook('YearVerify',1,zhook_handle)

END FUNCTION


FUNCTION MonthVerify(mo)
LOGICAL             :: MonthVerify
INTEGER, INTENT(IN) :: mo
REAL(KIND=jprd)     :: zhook_handle

IF (lhook) CALL dr_hook('MonthVerify',0,zhook_handle)

MonthVerify = IsInIntervalle(mo,1,12)

IF (lhook) CALL dr_hook('MonthVerify',1,zhook_handle)

END FUNCTION


FUNCTION DayVerify(jo,mo,an)
LOGICAL             :: DayVerify
INTEGER, INTENT(IN) :: jo,mo,an
REAL(KIND=jprd)     :: zhook_handle

IF (lhook) CALL dr_hook('DayVerify',0,zhook_handle)

DayVerify = IsInIntervalle(jo,1,NbreJourMois(mo,an))

IF (lhook) CALL dr_hook('DayVerify',1,zhook_handle)

END FUNCTION


FUNCTION HourVerify(he)
LOGICAL            :: HourVerify
INTEGER,INTENT(IN) :: he
REAL(KIND=jprd)    :: zhook_handle

IF (lhook) CALL dr_hook('HourVerify',0,zhook_handle)

HourVerify = IsInIntervalle(he,0,23)

IF (lhook) CALL dr_hook('HourVerify',1,zhook_handle)

END FUNCTION


FUNCTION MinSecVerify(MiSe)
LOGICAL            :: MinSecVerify
INTEGER,INTENT(IN) :: MiSe
REAL(KIND=jprd)    :: zhook_handle

IF (lhook) CALL dr_hook('MinSecVerify',0,zhook_handle)

MinSecVerify = IsInIntervalle(MiSe,0,59)

IF (lhook) CALL dr_hook('MinSecVerify',1,zhook_handle)

END FUNCTION


! Conversion de la partie entiere d'un jour julien en YYYYMMDD
! --------------------------------------------------------------------------------------------------

SUBROUTINE JulienToDate(xdate,jj,mm,an)
TYPE(TDate),INTENT(IN) :: xdate
INTEGER,INTENT(OUT)    :: jj,mm,an
INTEGER                :: Z,A,B,C,D,E
REAL(KIND=jprd)        :: zhook_handle

IF (lhook) CALL dr_hook('JulienToDate',0,zhook_handle)

Z = INT(xdate%DateInSeconds / JoToMs,KIND(Z))
A = Z + 1 + (Z*100-186721625)/3652425 - ((Z*100-186721625)/3652425)/4
B = A + 1524
C = (B*100-12210)/36525
D = (36525*C)/100
E = 10000*(B-D)/306001
jj = B-D-(E*306001)/10000
IF (E > 13) THEN
  mm = E-13
ELSE
  mm = E-1
ENDIF
IF (mm > 2) THEN
  an = C-4716
ELSE
  an = C-4715
ENDIF

IF (lhook) CALL dr_hook('JulienToDate',1,zhook_handle)

END SUBROUTINE

! Conversion de la partie fractionnaire d'un jour julien en hhmmss
! --------------------------------------------------------------------------------------------------

SUBROUTINE SecondsToHeure(xdate,he,mi,se)
TYPE(TDate),INTENT(IN) :: xdate
INTEGER,INTENT(OUT)    :: he,mi,se
INTEGER                :: sec
REAL(KIND=jprd)        :: zhook_handle

IF (lhook) CALL dr_hook('SecondsToHeure',0,zhook_handle)

sec = INT(MODULO(xdate%DateInSeconds,JoToMs),KIND(sec))
he = sec/3600
mi = MODULO(sec,3600)/60
se = MODULO(MODULO(sec,3600),60)

IF (lhook) CALL dr_hook('SecondsToHeure',1,zhook_handle)

END SUBROUTINE


! Ajoute une duree en secondes [0,86399] a une date
! --------------------------------------------------------------------------------------------------

FUNCTION Add_Date(date,seconds)
TYPE(TDate)           :: Add_Date
TYPE(TDate),INTENT(IN):: date
INTEGER,INTENT(IN)    :: seconds
REAL(KIND=jprd)       :: zhook_handle

IF (lhook) CALL dr_hook('Add_Date',0,zhook_handle)

Add_Date = date

IF (DateVerify(date) .AND. IsInIntervalle(ABS(seconds),0,86399)) THEN
  Add_Date%DateInSeconds = Add_Date%DateInSeconds + seconds
  IF (.NOT.DateVerify(Add_Date)) THEN
    Add_Date%DateInSeconds = DatMax - JoToMs
  ENDIF
ELSE
  Add_Date%DateInSeconds = DatMax - JoToMs
ENDIF

IF (lhook) CALL dr_hook('Add_Date',1,zhook_handle)

END FUNCTION


! Ajoute une grande duree en secondes a une date
! --------------------------------------------------------------------------------------------------

FUNCTION Add_BigDate(date,seconds)
TYPE(TDate)                   :: Add_BigDate
TYPE(TDate),INTENT(IN)        :: date
INTEGER(KIND=jpib),INTENT(IN) :: seconds
REAL(KIND=jprd)               :: zhook_handle

!IF (lhook) CALL dr_hook('AddBig_Date',0,zhook_handle)

Add_BigDate = date

IF (DateVerify(date)) THEN
  Add_BigDate%DateInSeconds = Add_BigDate%DateInSeconds + seconds
  IF (.NOT.DateVerify(Add_BigDate)) THEN
    Add_BigDate%DateInSeconds = DatMax - JoToMs
  ENDIF
ELSE
  Add_BigDate%DateInSeconds = DatMax - JoToMs
ENDIF

!IF (lhook) CALL dr_hook('Add_BigDate',1,zhook_handle)

END FUNCTION


! Difference en secondes entre deux dates
! --------------------------------------------------------------------------------------------------

FUNCTION Diff_Date(date1, date2)
INTEGER               :: Diff_Date
TYPE(TDate),INTENT(IN):: date1, date2
REAL(KIND=jprd)       :: zhook_handle

IF (lhook) CALL dr_hook('Diff_Date',0,zhook_handle)

Diff_Date = date1%DateInSeconds - date2%DateInSeconds

IF (lhook) CALL dr_hook('Diff_Date',1,zhook_handle)

END FUNCTION

! Impression d'une date (TDate)
! --------------------------------------------------------------------------------------------------

SUBROUTINE PrintDate(xdate)
TYPE(TDate),INTENT(IN) :: xdate
INTEGER                :: jo,mo,an,he,mi,se
REAL(KIND=jprd)        :: zhook_handle

IF (lhook) CALL dr_hook('PrintDate',0,zhook_handle)

CALL SecondsToHeure(xdate,he,mi,se)
CALL JulienToDate(xdate,jo,mo,an)
!WRITE(batout,'(2(I2.2,"/"),I4.4," -- ",2(I2.2,":"),I2.2)') jo,mo,an,he,mi,se
WRITE(*,'(2(I2.2,"/"),I4.4," -- ",2(I2.2,":"),I2.2)') jo,mo,an,he,mi,se

IF (lhook) CALL dr_hook('PrintDate',1,zhook_handle)

END SUBROUTINE PrintDate


! Retourne une date (TDate) sous forme de tableau
! --------------------------------------------------------------------------------------------------

FUNCTION Return_DateArray(xdate)
TYPE(TDate),INTENT(IN)           :: xdate
INTEGER,DIMENSION(6)             :: Return_DateArray
REAL(KIND=jprd)                  :: zhook_handle

IF (lhook) CALL dr_hook('Return_DateArray',0,zhook_handle)

CALL SecondsToHeure(xdate,Return_DateArray(4),Return_DateArray(5),Return_DateArray(6))
CALL JulienToDate(xdate,Return_DateArray(3),Return_DateArray(2),Return_DateArray(1))

IF (lhook) CALL dr_hook('Return_DateArray',1,zhook_handle)

END FUNCTION Return_DateArray

END MODULE
