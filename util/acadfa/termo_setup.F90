       SUBROUTINE TERMO_SETUP(LNHDYN,KFLEVG)
!
! * setup umoznujuci spustenie rutiny apache 
!
       USE YOMDYN   , ONLY : NDLNPR, RHYDR0
       USE YOMLUN   , ONLY : NULOUT
       USE YOMCT0   , ONLY : LAPRXPK
       USE YOMDIM   , ONLY : NFLEVG

!     #include "tsmbkind.h"

       LOGICAL LNHDYN
       INTEGER KDAT,KSSS,IPRINTLEV,KFLEVG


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
       RHYDR0=1.0
!
! * yomlun
!
       NULOUT=6
!
! * yomct0
!
       LAPRXPK=.FALSE.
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
