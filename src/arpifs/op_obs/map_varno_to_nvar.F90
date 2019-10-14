SUBROUTINE MAP_VARNO_TO_NVAR(KVARNO,CDLV,KVARL,KIMPLIED_VARNO)

! Match the variable numbers ("varno") of ODB with legacy obs operator and Jo table
! codes, superseding the old hvnmtlt.F90. Hopefully just a transitional
! arrangement until OOPS fully eliminates these legacy codes. In most cases
! the observation operators should be able to work directly with the varnos
! rather than using the old character codes. 

! PS, yes this may look inefficient - 
! if so it can be sorted later - but all these assignments will likely be compiled as
! part of the static object code of the subroutine, making that effectively a "one off"
! initialisation of clv(:) and ivarl(:). The only active part of the subroutine is the
! search and lookup at the end - which is cheap.

! Note that hop used to rely on a loop over the "implied" varno "x":
! do x=1,max
!   if true_varno == NVNUMB(x) then
!     obsop character code = clv(x)
!     Jo-table "nvar"      = ivarl(x)
!   endif
! enddo
!
! These implicit mappings were formerly set up in parallel in hvnmtlt.F90 and suvnmb.F90.
! The implied varno exists only as the hardcoded and meaningless number used 
! when people refer to e.g. VARNO%RAWBT and in the baffling central loop in the old hop.F90
 
! We are trying to get rid of that completely, but it needs to be done in stages.

! AUTHOR
! -------
! Alan Geer  27-May-2015 : Original

! MODIFICATIONS
! -------------

! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMCT0   , ONLY : LECMWF
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARCMA   , ONLY : JPMXVAR
USE YOMANCS  , ONLY : NMDI   
USE VARNO_MODULE, ONLY : VARNO
USE YOMCOSJO , ONLY : NVAR_T,NVAR_Z,NVAR_U,NVAR_DZ,NVAR_H,&
 & NVAR_PWC,NVAR_H2,NVAR_T2,NVAR_TD,NVAR_TD2,NVAR_TS,NVAR_RR,NVAR_SN,&
 & NVAR_PS,NVAR_DD,NVAR_FF,NVAR_RAD,NVAR_CC,NVAR_U10,NVAR_LH,&
 & NVAR_TCW,NVAR_Q,NVAR_TO3,NVAR_FFS,NVAR_APD,NVAR_RO,&
 & NVAR_HLS,NVAR_AOD,NVAR_N,NVAR_VSP,NVAR_DU,NVAR_DV,&
 & NVAR_LRA,NVAR_GHG,CVAR_GHG,NVAR_CHEM,CVAR_CHEM,NVAR_RFL,&
 & NVAR_COD,NVAR_RAO,NVAR_RFA,NVAR_ODA,NVAR_DOW,&
 & NVAR_SM, NVAR_SMN, NVAR_SFR, NVAR_LRR, NVAR_LBS, NVAR_PMSL,&
 & NVAR_TSTS, NVAR_PTEND, NVAR_VT, NVAR_W, NVAR_WW

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KVARNO 
CHARACTER(LEN=10) ,INTENT(OUT) :: CDLV
INTEGER(KIND=JPIM),INTENT(OUT) :: KVARL
INTEGER(KIND=JPIM),INTENT(OUT) :: KIMPLIED_VARNO

CHARACTER(LEN=10)  :: CLV(JPMXVAR) 
INTEGER(KIND=JPIM) :: IVARL(JPMXVAR), IVNUMB(JPMXVAR), IMPLIED_VARNO 
LOGICAL :: LLFOUND

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MAP_VARNO_TO_NVAR',0,ZHOOK_HANDLE)

! A - define the mapping between "implicit" varno and clv/nvar
! AJGDB I hope this can become a select case statement once the
! "implicit" varno has been eliminated (IVNUMB replacement)
IVARL(:)=0 
IVNUMB(:)=-1

KIMPLIED_VARNO=NMDI

<<<<<<< HEAD
CLV(:)='XXXXXXXXXX'
IVARL(:)=NMDI
=======
>>>>>>> mf-CY46T1_bf.02

CLV(1)='U'
IVARL(01)=NVAR_U
IVNUMB(01)=VARNO%U

CLV(2)='V'
IVARL(02)=NVAR_U
IVNUMB(02)=VARNO%V

CLV(3)='Z'
IVARL(03)=NVAR_Z
IVNUMB(03)=VARNO%Z

CLV(4)='DZ'  
IVARL(04)=NVAR_DZ
IVNUMB(04)=VARNO%DZ

CLV(5)='H'
IVARL(05)=NVAR_H
IVNUMB(05)=VARNO%RH

CLV(6)='PWC'   
IVARL(06)=NVAR_PWC
IVNUMB(06)=VARNO%PWC

CLV(7)='H2'
IVARL(07)=NVAR_H2
IVNUMB(07)=VARNO%RH2M

CLV(8)='T'
IVARL(08)=NVAR_T
IVNUMB(08)=VARNO%T

CLV(9)='TD'
IVARL(09)=NVAR_TD
IVNUMB(09)=VARNO%TD

CLV(10)='T2'
IVARL(10)=NVAR_T2
IVNUMB(10)=VARNO%T2M

CLV(11)='TD2'
IVARL(11)=NVAR_TD2
IVNUMB(11)=VARNO%TD2M

CLV(12)='TS'
IVARL(12)=NVAR_TS
IVNUMB(12)=VARNO%TS

CLV(13)='PTEND'
IVARL(13)=NVAR_PTEND
IVNUMB(13)=VARNO%PTEND

CLV(14)='W'
IVARL(14)=NVAR_W
IVNUMB(14)=VARNO%W

CLV(15)='WW'
IVARL(15)=NVAR_WW
IVNUMB(15)=VARNO%WW

CLV(34)='RR'
IVARL(34)=NVAR_RR
IVNUMB(34)=VARNO%RR

CLV(45)='N'
IVARL(45)=NVAR_N
IVNUMB(45)=VARNO%N

CLV(46)='SN'
IVARL(46)=NVAR_SN
IVNUMB(46)=VARNO%SFALL

CLV(47)='PS'
IVARL(47)=NVAR_PS
IVNUMB(47)=VARNO%PS

! AJGDB nasty special case from the old code - possibly to stop this variable being assimilated.
! It really needs to be removed from here when fully understood:
!CLV(48)='DD'   ! Wind direction (Obs operator not coded at present)
IVARL(48)=NVAR_DD
IVNUMB(48)=VARNO%DD

CLV(49)='FF'   ! Wind speed.
IVARL(49)=NVAR_FF
IVNUMB(49)=VARNO%FF

CLV(50)='RAD'
IVARL(50)=NVAR_RAD
IVNUMB(50)=VARNO%RAWBT

CLV(52)='CC'
IVARL(52)=NVAR_CC
IVNUMB(52)=VARNO%SATCL

CLV(54)='DU'
IVARL(54)=NVAR_DU
IVNUMB(54)=VARNO%DU

CLV(55)='DV'
IVARL(55)=NVAR_DV
IVNUMB(55)=VARNO%DV

CLV(56)='U10'
IVARL(56)=NVAR_U10
IVNUMB(56)=VARNO%U10M

CLV(57)='V10'
IVARL(57)=NVAR_U10
IVNUMB(57)=VARNO%V10M

CLV(58)='LH'   ! Layer RH
IVARL(58)=NVAR_LH
IVNUMB(58)=VARNO%RHLAY

CLV(60)='TCW'     ! Cloud water of a layer, or the total column
IVARL(60)=NVAR_TCW
IVNUMB(60)=VARNO%CLLQW

CLV(61)='V10'  ! Yes, V comes before U here
IVARL(61)=NVAR_U10
IVNUMB(61)=VARNO%SCATV

CLV(62)='U10'
IVARL(62)=NVAR_U10
IVNUMB(62)=VARNO%SCATU

CLV(63)='Q'
IVARL(63)=NVAR_Q
IVNUMB(63)=VARNO%Q

CLV(65)='FFS'     
IVARL(65)=NVAR_FFS
IVNUMB(65)=VARNO%SCATWS

CLV(66)='VSP'
IVARL(66)=NVAR_VSP
IVNUMB(66)=VARNO%VSP

CLV(67)='VT'
IVARL(67)=NVAR_VT
IVNUMB(67)=VARNO%VT

CLV(68)='TO3' 
IVARL(68)=NVAR_TO3
IVNUMB(68)=VARNO%O3LAY

CLV(73)='TSTS'     
IVARL(73)=NVAR_TSTS
IVNUMB(73)=VARNO%TSTS

CLV(74)='RFL'
IVARL(74)=NVAR_RFL
IVNUMB(74)=VARNO%REFL

CLV(75)='APD'
IVARL(75)=NVAR_APD
IVNUMB(75)=VARNO%APDSS

CLV(76)='RO '
IVARL(76)=NVAR_RO
IVNUMB(76)=VARNO%BEND_ANGLE

CLV(77)='HLS'
IVARL(77)=NVAR_HLS
IVNUMB(77)=VARNO%LOS

CLV(78)='AOD'
IVARL(78)=NVAR_AOD
IVNUMB(78)=VARNO%AEROD

CLV(79)='LRA'      
IVARL(79)=NVAR_LRA  
IVNUMB(79)=VARNO%LIMB_RADIANCE

CLV(80)=CVAR_CHEM(1)
IVARL(80)=NVAR_CHEM(1)
IVNUMB(80)=VARNO%CHEM1

CLV(81)=CVAR_CHEM(2)
IVARL(81)=NVAR_CHEM(2)
IVNUMB(81)=VARNO%CHEM2

CLV(82)=CVAR_CHEM(3)
IVARL(82)=NVAR_CHEM(3)
IVNUMB(82)=VARNO%CHEM3

CLV(83)=CVAR_CHEM(4)
IVARL(83)=NVAR_CHEM(4)
IVNUMB(83)=VARNO%CHEM4

CLV(84)=CVAR_CHEM(5)
IVARL(84)=NVAR_CHEM(5)
IVNUMB(84)=VARNO%CHEM5

CLV(85)='COD'
IVARL(85)=NVAR_COD
IVNUMB(85)=VARNO%COD

CLV(86)='RAO'
IVARL(86)=NVAR_RAO
IVNUMB(86)=VARNO%RAO

CLV(87)='ODA'
IVARL(87)=NVAR_ODA
IVNUMB(87)=VARNO%OD

CLV(88)='RFA'
IVARL(88)=NVAR_RFA
IVNUMB(88)=VARNO%RFLTNC

CLV(90)='SM '
IVARL(90)=NVAR_SM
IVNUMB(90)=VARNO%SOILM

! AJGDB this next code preserves bugs inherited from old suvnmb.F90 etc.
! If anyone starts assimilating normalised soil moisture they should probably
! experiment with mapping NVAR_SMN to VARNO%NSOILM instead.
CLV(91)='SMN'
IVARL(91)=NVAR_SMN
IVNUMB(91)=VARNO%FLGT_PHASE

CLV(93)='DOW'
IVARL(93)=NVAR_DOW
IVNUMB(93)=VARNO%DOPP

CLV(94)=CVAR_GHG(1)
IVARL(94)=NVAR_GHG(1)
IVNUMB(94)=VARNO%GHG1

CLV(95)=CVAR_GHG(2)
IVARL(95)=NVAR_GHG(2)
IVNUMB(95)=VARNO%GHG2

!AJGDB - where is GHG3?

CLV(97)='SFR'
IVARL(97)=NVAR_SFR
IVNUMB(97)=VARNO%BT_REAL

CLV(100)='LRR'
IVARL(100)=NVAR_LRR
IVNUMB(100)=VARNO%LNPRC

CLV(101)='LBS'
IVARL(101)=NVAR_LBS
IVNUMB(101)=VARNO%LIBKSC

CLV(108)='PMSL'
IVARL(108)=NVAR_PMSL
IVNUMB(108)=VARNO%PMSL




! B find the "implied" varno associated with the true varno
! AJGDB it would be nice to use the F2008 findloc here instead of 
! having to reinvent the wheel, but F2008 is not yet allowed for IFS
LLFOUND=.FALSE.
DO IMPLIED_VARNO=1,JPMXVAR
  IF(KVARNO == IVNUMB(IMPLIED_VARNO)) THEN
    LLFOUND=.TRUE.
    EXIT
  ENDIF
ENDDO

IF(LLFOUND) THEN
  ! Return the relevant character code and nvar number
  CDLV = CLV(IMPLIED_VARNO)
  KVARL = IVARL(IMPLIED_VARNO)
<<<<<<< HEAD
=======
  KIMPLIED_VARNO = IMPLIED_VARNO
ELSE
    CDLV='XXXXXXXXXX'
    KVARL=NMDI
>>>>>>> mf-CY46T1_bf.02
ENDIF

!WRITE (*,*) 'MAP_VARNO_TO_NVAR',KVARNO, KVARL, CDLV, KIMPLIED_VARNO

IF (LHOOK) CALL DR_HOOK('MAP_VARNO_TO_NVAR',1,ZHOOK_HANDLE)

END SUBROUTINE MAP_VARNO_TO_NVAR
