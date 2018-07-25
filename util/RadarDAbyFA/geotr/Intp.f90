 SUBROUTINE Intp(cmode)

 use mod_kons, only : jprb, jpim
 use mod_flds, only :  Cub1, Cub2, PTF5, PQF5, PUF5, PVF5, PPRESF5, PRH, PCLWF5, PCIWF5, PRWF5, PSWF5, PGWF5 
 use mod_flds, only :  PTF5o, PQF5o, PUF5o, PVF5o, PRHo, PCLWF5o, PCIWF5o, PRWF5o, PSWF5o, PGWF5o
 use mod_nml, only : lhydro

 IMPLICIT NONE

 character(len=2), intent(in) :: cmode

 integer :: i,ieps,ifldtype 

    SELECT CASE (cmode)

    CASE (' A')

    INTP1 : do i=1,9

    if ( i >= 5 .and. .not.lhydro ) cycle INTP1

    ifldtype=0
    ieps=0
    Cub1=0.0_jprb

    if ( i == 1 ) Cub1=PUF5o
    if ( i == 2 ) Cub1=PVF5o
    if ( i == 3 ) Cub1=PTF5o
    if ( i == 4 ) Cub1=PQF5o
    if ( i == 5 ) Cub1=PCLWF5o
    if ( i == 6 ) Cub1=PCIWF5o
    if ( i == 7 ) Cub1=PRWF5o
    if ( i == 8 ) Cub1=PGWF5o
    if ( i == 9 ) Cub1=PSWF5o
    if ( i >= 4 ) ieps=1

! mod2h (to obtain initial fields) 

    CALL InterpVert(1,ifldtype,ieps)

! increments on h levels 

    if ( i == 1 ) Cub1=PUF5-Cub2
    if ( i == 2 ) Cub1=PVF5-Cub2
    if ( i == 3 ) Cub1=PTF5-Cub2 
    if ( i == 4 ) Cub1=PQF5-Cub2
    if ( i == 5 ) Cub1=PCLWF5-Cub2
    if ( i == 6 ) Cub1=PCIWF5-Cub2
    if ( i == 7 ) Cub1=PRWF5-Cub2
    if ( i == 8 ) Cub1=PGWF5-Cub2
    if ( i == 9 ) Cub1=PSWF5-Cub2

! interpolate incr 2 mod levels 

    ieps=0
    CALL InterpVert(-2,ifldtype,ieps)

! final fields on mod levels ( for ODB differences take (PUF5 - PUF5o), etc... ) 

    if ( i == 1 ) PUF5=PUF5o+Cub2
    if ( i == 2 ) PVF5=PVF5o+Cub2
    if ( i == 3 ) PTF5=PTF5o+Cub2
    if ( i == 4 ) PQF5=PQF5o+Cub2
    if ( i == 5 ) PCLWF5=PCLWF5o+Cub2
    if ( i == 6 ) PCIWF5=PCIWF5o+Cub2
    if ( i == 7 ) PRWF5=PRWF5o+Cub2
    if ( i == 8 ) PGWF5=PGWF5o+Cub2
    if ( i == 9 ) PSWF5=PSWF5o+Cub2

    enddo INTP1

    Cub1=0.0_jprb
    ifldtype=1
    ieps=0
    CALL InterpVert(-1,ifldtype,ieps)
    PPRESF5=Cub2

! PTF5, PQF5, PPRESF5 (on mod) -> PRH (on mod) 

    if ( lhydro ) CALL mygprh

    CASE ('B1')

! mod2h (to obtain initial fields)

    INTP2 : do i=1,10

    if ( i >= 5 .and. .not.lhydro ) cycle INTP2

    ifldtype=0
    ieps=0
    Cub1=0.0_jprb

    if ( i == 1 )  Cub1=PUF5o
    if ( i == 2 )  Cub1=PVF5o
    if ( i == 3 )  Cub1=PTF5o
    if ( i == 4 )  Cub1=PQF5o
    if ( i == 5 )  Cub1=PCLWF5o
    if ( i == 6 )  Cub1=PCIWF5o
    if ( i == 7 )  Cub1=PRWF5o
    if ( i == 8 )  Cub1=PGWF5o
    if ( i == 9 )  Cub1=PSWF5o
    if ( i == 10 ) Cub1=PRHo
    if ( i >= 4 )  ieps=1
    if ( i == 10 ) ieps=2

    CALL InterpVert(1,ifldtype,ieps)

! keep increments on horizontal levels , these go straight to ODB 

    if ( i == 1 )  PUF5  =PUF5-Cub2
    if ( i == 2 )  PVF5  =PVF5-Cub2
    if ( i == 3 )  PTF5  =PTF5-Cub2
    if ( i == 4 )  PQF5  =PQF5-Cub2
    if ( i == 5 )  PCLWF5=PCLWF5-Cub2
    if ( i == 6 )  PCIWF5=PCIWF5-Cub2
    if ( i == 7 )  PRWF5 =PRWF5-Cub2
    if ( i == 8 )  PGWF5 =PGWF5-Cub2
    if ( i == 9 )  PSWF5 =PSWF5-Cub2
    if ( i == 10 ) PRH   =PRH-Cub2
    
    enddo INTP2

    CASE ('B2')

! interpolate incr 2 model levels

    INTP3 : do i=1,9

    if ( i >= 5 .and. .not.lhydro ) cycle INTP3

    if ( i == 1 ) Cub1=PUF5
    if ( i == 2 ) Cub1=PVF5
    if ( i == 3 ) Cub1=PTF5
    if ( i == 4 ) Cub1=PQF5
    if ( i == 5 ) Cub1=PCLWF5
    if ( i == 6 ) Cub1=PCIWF5
    if ( i == 7 ) Cub1=PRWF5
    if ( i == 8 ) Cub1=PGWF5
    if ( i == 9 ) Cub1=PSWF5

    ieps=0
    CALL InterpVert(-2,ifldtype,ieps)

! final fields on model levels. 

    if ( i == 1 ) PUF5=PUF5o+Cub2
    if ( i == 2 ) PVF5=PVF5o+Cub2
    if ( i == 3 ) PTF5=PTF5o+Cub2
    if ( i == 4 ) PQF5=PQF5o+Cub2
    if ( i == 5 ) PCLWF5=PCLWF5o+Cub2
    if ( i == 6 ) PCIWF5=PCIWF5o+Cub2
    if ( i == 7 ) PRWF5=PRWF5o+Cub2
    if ( i == 8 ) PGWF5=PGWF5o+Cub2
    if ( i == 9 ) PSWF5=PSWF5o+Cub2

    enddo INTP3

    Cub1=0.0_jprb
    ifldtype=1
    ieps=0
    CALL InterpVert(-1,ifldtype,ieps)
    PPRESF5=Cub2

! PTF5, PQF5, PPRESF5 (on mod) -> PRH (on mod)

    if ( lhydro ) CALL mygprh

    END SELECT

 END SUBROUTINE Intp
