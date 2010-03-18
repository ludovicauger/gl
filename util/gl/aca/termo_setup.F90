       SUBROUTINE TERMO_SETUP(LNHDYN,KFLEVG)
!
! * setup umoznujuci spustenie rutiny apache 
!
       USE glkind, ONLY: jpim,jprb
       USE YOMDYN   , ONLY : NDLNPR, RHYDR0
       USE YOMLUN   , ONLY : NULOUT
       USE YOMCT0   , ONLY : LAPRXPK
       USE YOMDIM   , ONLY : NFLEVG
       USE YOMDYNCORE, ONLY : LAQUA, RPLRADI, RCORIOI

!     #include "tsmbkind.h"

       LOGICAL LNHDYN
       INTEGER(KIND=jpim) KDAT,KSSS,IPRINTLEV,KFLEVG


!
! * yomdim
!
       NFLEVG=KFLEVG
!
! * yomdyn
!
       IF(LNHDYN)THEN
         NDLNPR=1
       ELSE
         NDLNPR=0
       ENDIF
       RHYDR0=1.0_jprb
!
! * yomlun
!
       NULOUT=6
!
! * yomct0
!
       LAPRXPK=.FALSE.
!
! * yomdyncore
       CALL SUDYNCORE
!
! * yomcst
!
       IPRINTLEV=2
       KDAT=19990327
       KSSS=86400
       CALL SUCST(NULOUT,KDAT,KSSS,IPRINTLEV)
!
       RETURN
       END 
