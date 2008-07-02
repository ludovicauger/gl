 MODULE bufr_module1
USE PARKIND1  ,ONLY : JPIM     ,JPRB

       implicit none

!-- BUFR variable

    INTEGER(KIND=JPIM), parameter :: jsup1 =   9
    INTEGER(KIND=JPIM), parameter :: jsec01=   3
    INTEGER(KIND=JPIM), parameter :: jsec11=  40
    INTEGER(KIND=JPIM), parameter :: jsec21=4096
    INTEGER(KIND=JPIM), parameter :: jsec31=   4
    INTEGER(KIND=JPIM), parameter :: jsec41=   2
    INTEGER(KIND=JPIM), parameter :: kelem1=160000


    INTEGER(KIND=JPIM), parameter :: kvals1=4096000
    INTEGER(KIND=JPIM), parameter :: kvals2=4096000
    INTEGER(KIND=JPIM), parameter :: kvals3=4096000
    INTEGER(KIND=JPIM), parameter :: kvals4=4096000

    INTEGER(KIND=JPIM)    :: ktdlen1, ktdlen2, ktdlen3, ktdlen4
    INTEGER(KIND=JPIM)    :: ktdexl1, ktdexl2, ktdexl3, ktdexl4

    INTEGER(KIND=JPIM), dimension(jsup1)  :: ksup1,ksup2,ksup3,ksup4
    INTEGER(KIND=JPIM), dimension(jsec01) :: ksec01,ksec02,ksec03,ksec04
    INTEGER(KIND=JPIM), dimension(jsec11) :: ksec11,ksec12,ksec13,ksec14
    INTEGER(KIND=JPIM), dimension(jsec21) :: ksec21,ksec22,ksec23,ksec24
    INTEGER(KIND=JPIM), dimension(jsec31) :: ksec31,ksec32,ksec33,ksec34
    INTEGER(KIND=JPIM), dimension(jsec41) :: ksec41,ksec42,ksec43,ksec44
    REAL(KIND=JPRB),    dimension(kvals1) ::values1,values2,values3,values4
    INTEGER(KIND=JPIM), dimension(kelem1) :: ktdlst1,ktdlst2,ktdlst3,ktdlst4
    INTEGER(KIND=JPIM), dimension(kelem1) :: ktdexp1,ktdexp2,ktdexp3,ktdexp4
    INTEGER(KIND=JPIM), dimension(kelem1) :: kdata1,kdata2,kdata3,kdata4


    character(len= 64), dimension(kelem1) :: cnames1,cnames2,cnames3,cnames4
    character(len= 24), dimension(kelem1) :: cunits1,cunits2,cunits3,cunits4
    character(len= 80), dimension(kelem1) :: cvals1,cvals2,cvals3,cvals4


 END MODULE bufr_module1
