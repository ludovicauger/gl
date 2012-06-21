      SUBROUTINE DFLTVV1(LDECMWF,KFLEV,PVALH,PVBH,PVP00)

#ifdef DOC

!**** *DFLTVV1*  - Routine to initialize default values of vertical coordinate

!     Purpose.
!     --------
!           Initialize default values of the hybrid-cordinate system of the
!           model.

!**   Interface.
!     ----------

!     *CALL* DFLTVV1

!        Explicit arguments :
!        --------------------
!          LDECMWF: .TRUE. if set -up of ECMWF, .FALSE. if METEO-FRANCE
!          KFLEV  : Number of vertical levels
!          PVALH  : Vertical function *A*
!          PVBH   : Vertical function *B*
!          PVP00  : Reference pressure

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------


!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib  *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original   : 95-01-05
!        L. Isaksen : 96-04-04  KFLEV=1 option added
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL PVALH(0:KFLEV), PVBH(0:KFLEV)

!     ------------------------------------------------------------------

!*         1. READ NAMELISTS.
!          ------------------

      IF (LDECMWF) THEN
        IF (KFLEV.EQ.19) THEN
          PVALH(0)=0.
          PVALH(1)= 2000.0
          PVALH(2)= 4000.0
          PVALH(3)= 6046.110595
          PVALH(4)= 8267.92756
          PVALH(5)= 10609.513232
          PVALH(6)= 12851.100169
          PVALH(7)= 14698.498086
          PVALH(8)= 15861.125180
          PVALH(9)= 16116.236610
          PVALH(10)= 15356.924115
          PVALH(11)= 13621.460403
          PVALH(12)= 11101.561987
          PVALH(13)= 8127.144155
          PVALH(14)= 5125.141747
          PVALH(15)= 2549.969411
          PVALH(16)= 783.195032
          PVALH(17)= 0.0
          PVALH(18)= 0.0
          PVALH(19)= 0.0
          PVBH(0)= 0.0000
          PVBH(1)= 0.0000
          PVBH(2)= 0.0000
          PVBH(3)= 0.0003389933
          PVBH(4)= 0.0033571866
          PVBH(5)= 0.0130700434
          PVBH(6)= 0.0340771467
          PVBH(7)= 0.0706498323
          PVBH(8)= 0.1259166826
          PVBH(9)= 0.2011954093
          PVBH(10)= 0.2955196487
          PVBH(11)= 0.4054091989
          PVBH(12)= 0.5249322235
          PVBH(13)= 0.6461079479
          PVBH(14)= 0.7596983769
          PVBH(15)= 0.8564375573
          PVBH(16)= 0.9287469142
          PVBH(17)= 0.9729851852
          PVBH(18)= 0.9922814815
          PVBH(19)= 1.0
        ELSEIF (KFLEV.EQ.31) THEN
          PVALH(0)= 0.
          PVALH(1)= 2000.000000
          PVALH(2)= 4000.000000
          PVALH(3)= 6000.000000
          PVALH(4)= 8000.000000
          PVALH(5)= 9976.135361
          PVALH(6)= 11820.539617
          PVALH(7)= 13431.393926
          PVALH(8)= 14736.356909
          PVALH(9)= 15689.207458
          PVALH(10)= 16266.610500
          PVALH(11)= 16465.005734
          PVALH(12)= 16297.619332
          PVALH(13)= 15791.598604
          PVALH(14)= 14985.269630
          PVALH(15)= 13925.517858
          PVALH(16)= 12665.291662
          PVALH(17)= 11261.228878
          PVALH(18)= 9771.406290
          PVALH(19)= 8253.212096
          PVALH(20)= 6761.341326
          PVALH(21)= 5345.914240
          PVALH(22)= 4050.717678
          PVALH(23)= 2911.569385
          PVALH(24)= 1954.805296
          PVALH(25)= 1195.889791
          PVALH(26)= 638.148911
          PVALH(27)= 271.626545
          PVALH(28)= 72.063577
          PVALH(29)= 0.000000
          PVALH(30)= 0.000000
          PVALH(31)= 0.000000
          PVBH(0)= 0.0000000000
          PVBH(1)= 0.0000000000
          PVBH(2)= 0.0000000000
          PVBH(3)= 0.0000000000
          PVBH(4)= 0.0000000000
          PVBH(5)= 0.0003908582
          PVBH(6)= 0.0029197006
          PVBH(7)= 0.0091941320
          PVBH(8)= 0.0203191555
          PVBH(9)= 0.0369748598
          PVBH(10)= 0.0594876397
          PVBH(11)= 0.0878949492
          PVBH(12)= 0.1220035886
          PVBH(13)= 0.1614415235
          PVBH(14)= 0.2057032385
          PVBH(15)= 0.2541886223
          PVBH(16)= 0.3062353873
          PVBH(17)= 0.3611450218
          PVBH(18)= 0.4182022749
          PVBH(19)= 0.4766881754
          PVBH(20)= 0.5358865832
          PVBH(21)= 0.5950842740
          PVBH(22)= 0.6535645569
          PVBH(23)= 0.7105944258
          PVBH(24)= 0.7654052430
          PVBH(25)= 0.8171669567
          PVBH(26)= 0.8649558510
          PVBH(27)= 0.9077158297
          PVBH(28)= 0.9442132326
          PVBH(29)= 0.9729851852
          PVBH(30)= 0.9922814815
          PVBH(31)= 1.0000000000
        ENDIF
      ELSE
        IF (KFLEV.EQ.15) THEN
          PVALH(0) =0.
          PVALH(1) =5000.000000
          PVALH(2) =8571.428570
          PVALH(3) =10879.120880
          PVALH(4) =12087.912090
          PVALH(5) =12362.637360
          PVALH(6) =11868.131870
          PVALH(7) =10769.230770
          PVALH(8) =9230.769230
          PVALH(9) =7417.582420
          PVALH(10)=5494.505490
          PVALH(11)=3626.373630
          PVALH(12)=1978.021980
          PVALH(13)=714.285710
          PVALH(14)=0.000000
          PVALH(15)=0.000000
          PVBH(0) =0.
          PVBH(1) =0.0000000000
          PVBH(2) =0.0271314286
          PVBH(3) =0.0773309890
          PVBH(4) =0.1465353846
          PVBH(5) =0.2306813187
          PVBH(6) =0.3257054945
          PVBH(7) =0.4275446154
          PVBH(8) =0.5321353846
          PVBH(9) =0.6354145055
          PVBH(10)=0.7333186813
          PVBH(11)=0.8217846154
          PVBH(12)=0.8967490110
          PVBH(13)=0.9541485714
          PVBH(14)=0.9899200000
          PVBH(15)=1.0000000000
        ELSEIF (KFLEV.EQ.21) THEN
          PVALH(0) =0.
          PVALH(1) =2718.281828
          PVALH(2) =4892.907290
          PVALH(3) =6566.796626
          PVALH(4) =7782.870076
          PVALH(5) =8584.047877
          PVALH(6) =9013.250271
          PVALH(7) =9113.397497
          PVALH(8) =8927.409793
          PVALH(9) =8498.207399
          PVALH(10)=7868.710554
          PVALH(11)=7081.839499
          PVALH(12)=6180.514472
          PVALH(13)=5207.655712
          PVALH(14)=4206.183460
          PVALH(15)=3219.017954
          PVALH(16)=2289.079434
          PVALH(17)=1459.288139
          PVALH(18)= 772.564309
          PVALH(19)= 271.828183
          PVALH(20)=    .000000
          PVALH(21)=   0.000000
          PVBH(0) =0.
          PVBH(1) =.0000000000
          PVBH(2) =.0137314671
          PVBH(3) =.0397781545
          PVBH(4) =.0767238156
          PVBH(5) =.1231522038
          PVBH(6) =.1776470723
          PVBH(7) =.2387921744
          PVBH(8) =.3051712636
          PVBH(9) =.3753680930
          PVBH(10)=.4479664161
          PVBH(11)=.5215499862
          PVBH(12)=.5947025565
          PVBH(13)=.6660078804
          PVBH(14)=.7340497113
          PVBH(15)=.7974118024
          PVBH(16)=.8546779070
          PVBH(17)=.9044317785
          PVBH(18)=.9452571703
          PVBH(19)=.9757378356
          PVBH(20)=.9944575277
          PVBH(21)=1.0000000000
        ELSEIF (KFLEV.EQ.24) THEN
          PVALH( 0) =     0.000000
          PVALH( 1) =  2718.281828
          PVALH( 2) =  4963.818991
          PVALH( 3) =  6768.844079
          PVALH( 4) =  8165.589682
          PVALH( 5) =  9186.288393
          PVALH( 6) =  9863.172800
          PVALH( 7) = 10228.475497
          PVALH( 8) = 10314.429072
          PVALH( 9) = 10153.266118
          PVALH(10) =  9777.219225
          PVALH(11) =  9218.520983
          PVALH(12) =  8509.403985
          PVALH(13) =  7682.100820
          PVALH(14) =  6768.844079
          PVALH(15) =  5801.866353
          PVALH(16) =  4813.400234
          PVALH(17) =  3835.678311
          PVALH(18) =  2900.933177
          PVALH(19) =  2041.397421
          PVALH(20) =  1289.303634
          PVALH(21) =   676.884408
          PVALH(22) =   236.372333
          PVALH(23) =     0.000000
          PVALH(24) =     0.000000
          PVBH( 0) = 0.0000000000
          PVBH( 1) = 0.0000000000
          PVBH( 2) = 0.0105139689
          PVBH( 3) = 0.0306022548
          PVBH( 4) = 0.0593252058
          PVBH( 5) = 0.0957431701
          PVBH( 6) = 0.1389164957
          PVBH( 7) = 0.1879055308
          PVBH( 8) = 0.2417706234
          PVBH( 9) = 0.2995721218
          PVBH(10) = 0.3603703740
          PVBH(11) = 0.4232257281
          PVBH(12) = 0.4871985322
          PVBH(13) = 0.5513491346
          PVBH(14) = 0.6147378832
          PVBH(15) = 0.6764251262
          PVBH(16) = 0.7354712117
          PVBH(17) = 0.7909364878
          PVBH(18) = 0.8418813027
          PVBH(19) = 0.8873660044
          PVBH(20) = 0.9264509411
          PVBH(21) = 0.9581964609
          PVBH(22) = 0.9816629119
          PVBH(23) = 0.9959106422
          PVBH(24) = 1.0000000000
        ENDIF
      ENDIF
      IF (KFLEV.EQ.1) THEN
        PVALH( 0) = 0.0000000000
        PVALH( 1) = 0.0000000000
        PVBH( 0)  = 0.0000000000
        PVBH( 1)  = 1.0000000000
      ENDIF

      PVP00 = 101325.

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE DFLTVV1


