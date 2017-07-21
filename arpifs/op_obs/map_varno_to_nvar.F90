SUBROUTINE MAP_VARNO_TO_NVAR(KVARNO,CDLV,KVARL)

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
!   if true_varno == nvnumb(x) then
!     obsop character code = clv(x)
!     Jo-table "nvar"      = ivarl(x)
!   endif
! enddo
!
! These implicit mappings were set up in parallel in hvnmtlt.F90 and suvnmb.F90.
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
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVNMB  , ONLY : NVNUMB
USE PARCMA   , ONLY : JPMXVAR
USE YOMANCS  , ONLY : NMDI   
USE VARNO_MODULE, ONLY : VARNO
USE YOMCOSJO , ONLY : NVAR_T,NVAR_Z,NVAR_U,NVAR_DZ,NVAR_H,&
 & NVAR_PWC,NVAR_H2,NVAR_T2,NVAR_TS,NVAR_RR,NVAR_SN,&
 & NVAR_PS,NVAR_DD,NVAR_FF,NVAR_RAD,NVAR_CC,NVAR_U10,NVAR_LH,&
 & NVAR_TCW,NVAR_Q,NVAR_TO3,NVAR_FFS,NVAR_APD,NVAR_RO,&
 & NVAR_HLS,NVAR_AOD,&
 & NVAR_LRA,NVAR_GHG,CVAR_GHG,NVAR_CHEM,CVAR_CHEM,NVAR_RFL,&
 & NVAR_COD,NVAR_RAO,NVAR_RFA,NVAR_ODA,NVAR_DOW,&
 & NVAR_SM, NVAR_SMN, NVAR_SFR, NVAR_LRR, NVAR_LBS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KVARNO 
CHARACTER(LEN=10) ,INTENT(OUT) :: CDLV
INTEGER(KIND=JPIM),INTENT(OUT) :: KVARL

CHARACTER(LEN=10)  :: CLV(JPMXVAR) 
INTEGER(KIND=JPIM) :: IVARL(JPMXVAR), IMPLIED_VARNO 
LOGICAL :: LLFOUND

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MAP_VARNO_TO_NVAR',0,ZHOOK_HANDLE)

! A - define the mapping between "implicit" varno and clv/nvar
! AJGDB I hope this can become a select case statement once the
! "implicit" varno has been eliminated (nvnumb replacement)

CLV(:)='XXXXXXXXXX'
IVARL(:)=NMDI ! F.S changed default value for init
!because return IVARL=0 if missing KVARL item 
!(ex: KVARNO=59 -> IMPLIED_VARNO=9 -> IVARL(9) missing -> lead to KVARL=0)

CLV(1)='U'
IVARL(01)=NVAR_U

CLV(2)='V'
IVARL(02)=NVAR_U

CLV(3)='Z'
IVARL(03)=NVAR_Z

CLV(4)='DZ'  
IVARL(04)=NVAR_DZ

CLV(5)='H'
IVARL(05)=NVAR_H

CLV(6)='PWC'   
IVARL(06)=NVAR_PWC

CLV(7)='H2'
IVARL(07)=NVAR_H2

CLV(8)='T'
IVARL(08)=NVAR_T

CLV(10)='T2'
IVARL(10)=NVAR_T2

CLV(12)='TS'
IVARL(12)=NVAR_TS

CLV(34)='RR'
IVARL(34)=NVAR_RR

CLV(46)='SN'
IVARL(46)=NVAR_SN

CLV(47)='PS'
IVARL(47)=NVAR_PS

! AJGDB nasty special case from the old code - possibly to stop this variable being assimialted.
! It really needs to be removed from here when fully understood:
!CLV(48)='DD'   ! Wind direction (Obs operator not coded at present)
IVARL(48)=NVAR_DD

CLV(49)='FF'   ! Wind speed.
IVARL(49)=NVAR_FF

CLV(50)='RAD'
IVARL(50)=NVAR_RAD

CLV(52)='CC'
IVARL(52)=NVAR_CC

CLV(56)='U10'
IVARL(56)=NVAR_U10

CLV(57)='V10'
IVARL(57)=NVAR_U10

CLV(58)='LH'   ! Layer RH
IVARL(58)=NVAR_LH

CLV(60)='TCW'     ! Cloud water of a layer, or the total column
IVARL(60)=NVAR_TCW

CLV(61)='V10'  ! Yes, V comes before U
IVARL(61)=NVAR_U10

CLV(62)='U10'
IVARL(62)=NVAR_U10

CLV(63)='Q'
IVARL(63)=NVAR_Q

CLV(68)='TO3' 
IVARL(68)=NVAR_TO3

CLV(65)='FFS'     
IVARL(65)=NVAR_FFS

CLV(74)='RFL'
IVARL(74)=NVAR_RFL

CLV(75)='APD'
IVARL(75)=NVAR_APD

CLV(76)='RO '
IVARL(76)=NVAR_RO

CLV(77)='HLS'
IVARL(77)=NVAR_HLS

CLV(78)='AOD'
IVARL(78)=NVAR_AOD

CLV(79)='LRA'      
IVARL(79)=NVAR_LRA  

CLV(80)=CVAR_CHEM(1)
IVARL(80)=NVAR_CHEM(1)

CLV(81)=CVAR_CHEM(2)
IVARL(81)=NVAR_CHEM(2)

CLV(82)=CVAR_CHEM(3)
IVARL(82)=NVAR_CHEM(3)

CLV(83)=CVAR_CHEM(4)
IVARL(83)=NVAR_CHEM(4)

CLV(84)=CVAR_CHEM(5)
IVARL(84)=NVAR_CHEM(5)

CLV(85)='COD'
IVARL(85)=NVAR_COD

CLV(86)='RAO'
IVARL(86)=NVAR_RAO

CLV(87)='ODA'
IVARL(87)=NVAR_ODA

CLV(88)='RFA'
IVARL(88)=NVAR_RFA

CLV(90)='SM '
IVARL(90)=NVAR_SM

CLV(91)='SMN'
IVARL(91)=NVAR_SMN

CLV(93)='DOW'
IVARL(93)=NVAR_DOW

CLV(94)=CVAR_GHG(1)
IVARL(94)=NVAR_GHG(1)

CLV(95)=CVAR_GHG(2)
IVARL(95)=NVAR_GHG(2)

CLV(97)='SFR'
IVARL(97)=NVAR_SFR

CLV(100)='LRR'
IVARL(100)=NVAR_LRR

CLV(101)='LBS'
IVARL(101)=NVAR_LBS

! B find the "implied" varno associated with the true varno
! AJGDB it would be nice to use the F2008 findloc here instead of 
! having to reinvent the wheel, but F2008 is not yet allowed for IFS
LLFOUND=.FALSE.
DO IMPLIED_VARNO=1,JPMXVAR
  IF(KVARNO == NVNUMB(IMPLIED_VARNO)) THEN
    LLFOUND=.TRUE.
    EXIT
  ENDIF
ENDDO

IF(LLFOUND) THEN
  ! Return the relevant character code and nvar number
  CDLV = CLV(IMPLIED_VARNO)
  KVARL = IVARL(IMPLIED_VARNO)
ENDIF

IF (LHOOK) CALL DR_HOOK('MAP_VARNO_TO_NVAR',1,ZHOOK_HANDLE)

END SUBROUTINE MAP_VARNO_TO_NVAR
