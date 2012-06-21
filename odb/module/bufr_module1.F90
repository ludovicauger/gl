 MODULE bufr_module1
#include "tsmbkind.h"

       implicit none

!-- BUFR variable

    INTEGER_M, parameter :: jsup1 =   9
    INTEGER_M, parameter :: jsec01=   3
    INTEGER_M, parameter :: jsec11=  40
    INTEGER_M, parameter :: jsec21=  64
    INTEGER_M, parameter :: jsec31=   4
    INTEGER_M, parameter :: jsec41=   2
    INTEGER_M, parameter :: kelem1=80000


    INTEGER_M, parameter :: kvals1=360000
    INTEGER_M, parameter :: kvals2=360000
    INTEGER_M, parameter :: kvals3=360000
    INTEGER_M, parameter :: kvals4=360000

    INTEGER_M    :: ktdlen1, ktdlen2, ktdlen3, ktdlen4
    INTEGER_M    :: ktdexl1, ktdexl2, ktdexl3, ktdexl4

    INTEGER_M, dimension(jsup1)  :: ksup1,ksup2,ksup3,ksup4
    INTEGER_M, dimension(jsec01) :: ksec01,ksec02,ksec03,ksec04
    INTEGER_M, dimension(jsec11) :: ksec11,ksec12,ksec13,ksec14
    INTEGER_M, dimension(jsec21) :: ksec21,ksec22,ksec23,ksec24
    INTEGER_M, dimension(jsec31) :: ksec31,ksec32,ksec33,ksec34
    INTEGER_M, dimension(jsec41) :: ksec41,ksec42,ksec43,ksec44
    REAL_B,    dimension(kvals1) ::values1,values2,values3,values4
    INTEGER_M, dimension(kelem1) :: ktdlst1,ktdlst2,ktdlst3,ktdlst4
    INTEGER_M, dimension(kelem1) :: ktdexp1,ktdexp2,ktdexp3,ktdexp4
    INTEGER_M, dimension(kelem1) :: kdata1,kdata2,kdata3,kdata4


    character(len= 64), dimension(kelem1) :: cnames1,cnames2,cnames3,cnames4
    character(len= 24), dimension(kelem1) :: cunits1,cunits2,cunits3,cunits4
    character(len= 80), dimension(kelem1) :: cvals1,cvals2,cvals3,cvals4


 END MODULE bufr_module1
