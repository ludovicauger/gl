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
    REAL(KIND=JPRB),    allocatable :: values1(:),values2(:),values3(:),values4(:)
    INTEGER(KIND=JPIM), allocatable :: ktdlst1(:),ktdlst2(:),ktdlst3(:),ktdlst4(:)
    INTEGER(KIND=JPIM), allocatable :: ktdexp1(:),ktdexp2(:),ktdexp3(:),ktdexp4(:)
    INTEGER(KIND=JPIM), allocatable :: kdata1(:),kdata2(:),kdata3(:),kdata4(:)


    character(len= 64), allocatable :: cnames1(:),cnames2(:),cnames3(:),cnames4(:)
    character(len= 24), allocatable :: cunits1(:),cunits2(:),cunits3(:),cunits4(:)
    character(len= 80), allocatable :: cvals1(:),cvals2(:),cvals3(:),cvals4(:)

CONTAINS
!================================
SUBROUTINE BUFR1_ALLOC

ALLOCATE(values1(kvals1))
ALLOCATE(values2(kvals1))
ALLOCATE(values3(kvals1))
ALLOCATE(values4(kvals1))
ALLOCATE(ktdlst1(kelem1))
ALLOCATE(ktdlst2(kelem1))
ALLOCATE(ktdlst3(kelem1))
ALLOCATE(ktdlst4(kelem1))
ALLOCATE(ktdexp1(kelem1))
ALLOCATE(ktdexp2(kelem1))
ALLOCATE(ktdexp3(kelem1))
ALLOCATE(ktdexp4(kelem1))
ALLOCATE(kdata1(kelem1))
ALLOCATE(kdata2(kelem1))
ALLOCATE(kdata3(kelem1))
ALLOCATE(kdata4(kelem1))
ALLOCATE(cnames1(kelem1))
ALLOCATE(cnames2(kelem1))
ALLOCATE(cnames3(kelem1))
ALLOCATE(cnames4(kelem1))
ALLOCATE(cunits1(kelem1))
ALLOCATE(cunits2(kelem1))
ALLOCATE(cunits3(kelem1))
ALLOCATE(cunits4(kelem1))
ALLOCATE(cvals1(kelem1))
ALLOCATE(cvals2(kelem1))
ALLOCATE(cvals3(kelem1))
ALLOCATE(cvals4(kelem1))

END SUBROUTINE BUFR1_ALLOC
!================================
 END MODULE bufr_module1
