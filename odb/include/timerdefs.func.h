!-----------------------------------------------------------------------
!**   Timer
INTEGER(KIND=JPIM) :: t1, t2, t2global, iusrcl
REAL(KIND=JPRD) :: tbytes
REAL(KIND=JPRD) :: t1r, t2r, util_walltime
external iusrcl
REAL(KIND=JPRD) :: timediff, MBsecs
timediff(t1,t2) = (dble(t2-t1) * 0.001_JPRD)
MBsecs(tbytes,t1,t2) = &
    &(tbytes / (max(1D-20,timediff(t1,t2)) * 1048576D0 ))
REAL(KIND=JPRD) :: imbalance
imbalance(t1,t2,t2global) = (&
    &(timediff(t1,t2global) - timediff(t1,t2)) /&
    &max(1D-20,timediff(t1,t2)) ) * 100D0

9000 format(1x,a,' : Time = ',f9.3,' sec.')
9100 format(1x,a,' : Time = ',f9.3,' sec.',:,', ',f10.3,' MB/s')
9200 format(1x,a,' : Time = ',f9.3,' sec.',:,&
    &' using ',i4,' processor(s)')
9300 format(1x,a,' : Load imbalance ',f8.2,'% on processor ',i4)
