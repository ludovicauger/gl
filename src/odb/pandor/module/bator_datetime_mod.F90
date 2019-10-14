! ======== ========= ========= ========= ========= ========= ========= ========= ========= =========
! Module name       : bator_DateTime_mod
! Creation date     : 01/07/2005
! actual version    : 1.3
! Author            : Frank GUILLAUME - CNRM/GMAP/OBS
! Description       : time management module based on Julian day. 
! -------- --------- --------- --------- --------- --------- --------- --------- --------- ---------
! History           |     0.1 | first draft
!                   |     1.0 | adaptation for Bator uses
!                   |     1.1 | add Diff_Date
!                   |     1.2 | add Add_BigDate (for netcdf files)
!                   |     1.3 | delete Add_BigDate (replaced by AddDate), add CreateFicdate,
!                   |         | VerifDate
! ======== ========= ========= ========= ========= ========= ========= ========= ========= =========

MODULE bator_datetime_mod

USE PARKIND1, ONLY     : jprb,jpib,jpim, jprd
USE YOMHOOK , ONLY     : lhook, Dr_Hook

IMPLICIT NONE
PRIVATE

PUBLIC :: NewDate, CreateFicdate, ReturnDateArray, AddDate, DiffDate, PrintDate, VerifDate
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

INTERFACE DateVerify
  MODULE PROCEDURE DateTabVerify,DateTDateVerify
END INTERFACE
INTERFACE NewDate
  MODULE PROCEDURE NewDateFromArray,NewDateFromString,NewDateFromInteger
END INTERFACE
CONTAINS

! Fonctions d'initialisation d'un objet date a partir d'un tableau
! --------------------------------------------------------------------------------------------------

FUNCTION NewDateFromArray(date)
TYPE(TDate)                      :: NewDateFromArray
INTEGER,DIMENSION(6),INTENT(IN)  :: date
REAL(KIND=jprd)                  :: zhook_handle

IF (lhook) CALL dr_hook('New_DateFromArray',0,zhook_handle)

IF (DateVerify(date)) THEN
  NewDateFromArray = TDate(DateToSeconds(DateToJulien(date),HeureToSeconds(date)))
ELSE
  NewDateFromArray = TDate(DatMax - JoToMs)
ENDIF

IF (lhook) CALL dr_hook('NewDateFromArray',1,zhook_handle)

END FUNCTION


! Fonctions d'initialisation d'un objet date a partir de chaines
! --------------------------------------------------------------------------------------------------

FUNCTION NewDateFromString(date,time)
TYPE(TDate)                      :: NewDateFromString
CHARACTER(LEN=*),INTENT(IN)      :: date
CHARACTER(LEN=*),INTENT(IN)      :: time
INTEGER,DIMENSION(6)             :: dateout
INTEGER                          :: ret1, ret2
REAL(KIND=jprd)                  :: zhook_handle

IF (lhook) CALL dr_hook('NewDateFromString',0,zhook_handle)



READ(date,'(I4.4,2(I2.2))',IOSTAT=ret1) dateout(1),dateout(2),dateout(3)
READ(time,'(3(I2.2))',IOSTAT=ret2) dateout(4),dateout(5),dateout(6)

IF (ret1+ret2 == 0 .AND. len(trim(date)) == 8 .AND. len(trim(time)) == 6) THEN
  NewDateFromString = NewDateFromArray(dateout)
ELSE
  NewDateFromString = TDate(DatMax - JoToMs)
ENDIF

IF (lhook) CALL dr_hook('NewDateFromString',1,zhook_handle)

END FUNCTION


! Fonctions d'initialisation d'un objet date à partir de date & heure (integers)
! --------------------------------------------------------------------------------------------------

FUNCTION NewDateFromInteger(date,time)
TYPE(TDate)                      :: NewDateFromInteger
INTEGER(KIND=jpim),INTENT(IN)    :: date
INTEGER(KIND=jpim),INTENT(IN)    :: time
INTEGER,DIMENSION(6)             :: dateout
INTEGER                          :: ret1, ret2
REAL(KIND=jprd)                  :: zhook_handle

IF (lhook) CALL dr_hook('NewDateFromInteger',0,zhook_handle)

dateout(1) = INT(date/10000)         ! annee
dateout(2) = MOD(INT(date/100),100)  ! mois
dateout(3) = MOD(date,100)           ! jour
dateout(4) = time/10000              ! heure
dateout(5) = MOD(INT(time/100),100)  ! minutes 
dateout(6) = MOD(time,100)           ! secondes

NewDateFromInteger = NewDateFromArray(dateout)

IF (lhook) CALL dr_hook('NewDateFromInteger',1,zhook_handle)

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


! Ajoute une duree en secondes a une date
! --------------------------------------------------------------------------------------------------

FUNCTION AddDate(date,seconds)
TYPE(TDate)                   :: AddDate
TYPE(TDate),INTENT(IN)        :: date
INTEGER(KIND=jpib),INTENT(IN) :: seconds
REAL(KIND=jprd)               :: zhook_handle

IF (lhook) CALL dr_hook('AddDate',0,zhook_handle)

AddDate = date

IF (DateVerify(date)) THEN
  AddDate%DateInSeconds = AddDate%DateInSeconds + seconds
  IF (.NOT.DateVerify(AddDate)) THEN
    AddDate%DateInSeconds = DatMax - JoToMs
  ENDIF
ELSE
  AddDate%DateInSeconds = DatMax - JoToMs
ENDIF

IF (lhook) CALL dr_hook('AddDate',1,zhook_handle)

END FUNCTION


! Difference en secondes entre deux dates
! --------------------------------------------------------------------------------------------------

FUNCTION DiffDate(date1, date2)
INTEGER(KIND=jpib)    :: DiffDate
TYPE(TDate),INTENT(IN):: date1, date2
REAL(KIND=jprd)       :: zhook_handle

IF (lhook) CALL dr_hook('Diff_Date',0,zhook_handle)

DiffDate = date1%DateInSeconds - date2%DateInSeconds

IF (lhook) CALL dr_hook('DiffDate',1,zhook_handle)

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

WRITE(*,'("*** ",2(I2.2,"/"),I4.4," -- ",2(I2.2,":"),I2.2)') jo,mo,an,he,mi,se

IF (lhook) CALL dr_hook('PrintDate',1,zhook_handle)

END SUBROUTINE PrintDate


! Retourne une date (TDate) sous forme de tableau
! --------------------------------------------------------------------------------------------------

FUNCTION ReturnDateArray(xdate)
TYPE(TDate),INTENT(IN)           :: xdate
INTEGER,DIMENSION(6)             :: ReturnDateArray
REAL(KIND=jprd)                  :: zhook_handle

IF (lhook) CALL dr_hook('ReturnDateArray',0,zhook_handle)

CALL SecondsToHeure(xdate,ReturnDateArray(4),ReturnDateArray(5),ReturnDateArray(6))
CALL JulienToDate(xdate,ReturnDateArray(3),ReturnDateArray(2),ReturnDateArray(1))

IF (lhook) CALL dr_hook('ReturnDateArray',1,zhook_handle)

END FUNCTION ReturnDateArray


! retourne un tableau TabSlots (anciennement fichier ficdate)
! --------------------------------------------------------------------------------------------------

SUBROUTINE CreateFicdate(NbSlots,AnalysisDate,WinLen,WinShift,SlotLen,CenterLen,TabSlots,iret)

TYPE(TDate),INTENT(IN)               :: AnalysisDate
INTEGER(KIND=jpim),INTENT(IN)        :: NbSlots
INTEGER(KIND=jpib),INTENT(IN)        :: WinLen,WinShift,SlotLen,CenterLen
INTEGER(KIND=jpim),INTENT(OUT)       :: iret
TYPE(TDate),DIMENSION(:),INTENT(OUT) :: TabSlots
TYPE(TDate)                          :: WinBegin, WinEnd, CenterBegin, CenterEnd, NormalSlot, BorderSlot
INTEGER(KIND=jpim)                   :: NbSlotsBefore, NbSlotsAfter, ReliquatBefore, ReliquatAfter
INTEGER(KIND=jpib)                   :: StdLen, LastLen
INTEGER(KIND=jpim)                   :: i
<<<<<<< HEAD
REAL(KIND=jprb)                      :: zhook_handle
=======
REAL(KIND=jprd)                      :: zhook_handle
>>>>>>> mf-CY46T1_bf.02

IF (LHOOK) CALL DR_HOOK('CREATEFICDATE',0,ZHOOK_HANDLE)

iret           = 0
ReliquatBefore = 0
ReliquatAfter  = 0

IF (CenterLen==0 .AND. NbSlots>0 .AND. WinLen>0 .AND. (WinShift>-WinLen .AND. WinShift <=0)) THEN
  TabSlots(1)   = AddDate(AnalysisDate,WinShift*60)
  StdLen        = NINT(WinLen*60./NbSlots)
  IF (MOD(WinLen,NbSlots) == 0) THEN
    DO i = 2, NbSlots+1
      TabSlots(i) = AddDate(TabSlots(1),(i-1)*StdLen)
    ENDDO
    WRITE(*,'("*** INFO - BATOR : ",I4," Timeslot(s) de ",I6," sec. generes")') NbSlots,StdLen
  ELSE
    LastLen = WinLen*60 - (NbSlots-1)*StdLen
    DO i = 2, NbSlots
      TabSlots(i) = AddDate(TabSlots(1),(i-1)*StdLen)
    ENDDO
    TabSlots(NbSlots+1) = AddDate(TabSlots(NbSlots),LastLen)
    WRITE(*,'("*** INFO - BATOR : ",I4," Timeslot(s) de ",I6," sec. + 1 de ",I6," sec. generes")') NbSlots-1,StdLen,LastLen
  ENDIF
ELSEIF (Winlen>0 .AND. NbSlots>0 .AND. CenterLen>0 .AND. SlotLen>0 .AND. WinLen>SlotLen .AND. WinLen>CenterLen &
      & .AND. WinShift<=-NINT(REAL(CenterLen)/2.) .AND. WinShift>(NINT(REAL(CenterLen)/2.)-WinLen)) THEN
  WinBegin      = AddDate(AnalysisDate,WinShift*60)
  WinEnd        = AddDate(WinBegin,Winlen*60)
  CenterBegin   = AddDate(AnalysisDate,-(CenterLen*60)/2)
  CenterEnd     = AddDate(CenterBegin,CenterLen*60)
  NbSlotsBefore = DiffDate(CenterBegin,WinBegin) / (SlotLen*60)
  NbSlotsAfter  = DiffDate(WinEnd,CenterEnd) / (SlotLen*60)
  IF (MOD(DiffDate(CenterBegin,WinBegin),(SlotLen*60)) /= 0) ReliquatBefore = 1
  IF (MOD(DiffDate(WinEnd,CenterEnd),(SlotLen*60)) /= 0)     ReliquatAfter  = 1

  IF (NbSlotsBefore+ReliquatBefore+NbSlotsAfter+ReliquatAfter+1 == NbSlots) THEN
    TabSlots(1) = WinBegin
    DO i = (1+ReliquatBefore), (ReliquatBefore+NbSlotsBefore)
      TabSlots(i) = AddDate(CenterBegin, -SlotLen*60*(ReliquatBefore+NbSlotsBefore+1-i))
    ENDDO
    TabSlots(ReliquatBefore+NbSlotsBefore+1) = CenterBegin
    TabSlots(ReliquatBefore+NbSlotsBefore+2) = CenterEnd
    DO i= (ReliquatBefore+NbSlotsBefore+3), NbSlots
      TabSlots(i) = AddDate(CenterEnd,SlotLen*60*(i-ReliquatBefore-NbSlotsBefore-2))
    ENDDO
    TabSlots(NbSlots+1) = WinEnd
    WRITE(*,'("*** INFO - BATOR : Timeslots centres generes")')
  ELSE
    WRITE(*,'("*** INFO - BATOR : ",I4," Timeslots demandes<>",I4," impossibles avec les parametres fournis" )') NbSlots, &
          & NbSlotsBefore+ReliquatBefore+NbSlotsAfter+ReliquatAfter+1
    iret = -1
  ENDIF
ELSE
  WRITE(*,'("*** INFO - BATOR : parametres de creation des Timeslots incoherents")')
  iret = -1
ENDIF
IF (LHOOK) CALL DR_HOOK('CREATEFICDATE',1,ZHOOK_HANDLE)

END SUBROUTINE CreateFicdate


! verifie que la date est bien dans la fenêtre d'assimilation
! -----------------------------------------------------------

FUNCTION VerifDate(kdate,TabSlots)

  LOGICAL                             :: VerifDate
  TYPE(TDate),DIMENSION(:),INTENT(IN) :: TabSlots
  INTEGER(KIND=JPIM), INTENT(IN)      :: kdate(6)
  TYPE(TDate)                         :: ObsDate
  REAL(KIND=JPRD)                     :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('VERIFDATE',0,ZHOOK_HANDLE)

  VerifDate = .TRUE.

  ObsDate = NewDate(kdate(:))
  IF (OBsDate%DateInSeconds<TabSlots(1)%DateInSeconds .OR. OBsDate%DateInSeconds>=TabSlots(size(TabSlots))%DateInSeconds) THEN
    VerifDate = .FALSE.
  ENDIF

  IF (LHOOK) CALL DR_HOOK('VERIFDATE',1,ZHOOK_HANDLE)
END FUNCTION VerifDate

END MODULE
