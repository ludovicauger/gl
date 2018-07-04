	SUBROUTINE nrbcucof(y,y1,y2,y12,d1,d2,c)
	USE mod_kons, only : jprb 
	IMPLICIT NONE
	REAL(kind=jprb), INTENT(IN) :: d1,d2
	REAL(kind=jprb), DIMENSION(4), INTENT(IN) :: y,y1,y2,y12
	REAL(kind=jprb), DIMENSION(4,4), INTENT(OUT) :: c
	REAL(kind=jprb), DIMENSION(16) :: x
	REAL(kind=jprb), DIMENSION(16,16) :: wt
	DATA wt /1.0_jprb,0.0_jprb,-3.0_jprb,2.0_jprb,4*0.0_jprb,-3.0_jprb,0.0_jprb,9.0_jprb,&
                -6.0_jprb,2.0_jprb,0.0_jprb,-6.0_jprb,4.0_jprb,&
		8*0.0_jprb,3.0_jprb,0.0_jprb,-9.0_jprb,6.0_jprb,-2.0_jprb,0.0_jprb,6.0_jprb,-4.0_jprb,&
                10*0.0_jprb,9.0_jprb,-6.0_jprb,2*0.0_jprb,-6.0_jprb,4.0_jprb,2*0.0_jprb,&
                3.0_jprb,-2.0_jprb,6*0.0_jprb,-9.0_jprb,6.0_jprb,&
		2*0.0_jprb,6.0_jprb,-4.0_jprb,4*0.0_jprb,1.0_jprb,0.0_jprb,-3.0_jprb,2.0_jprb,&
                -2.0_jprb,0.0_jprb,6.0_jprb,-4.0_jprb,1.0_jprb,0.0_jprb,-3.0_jprb,2.0_jprb,8*0.0_jprb,&
                -1.0_jprb,0.0_jprb,3.0_jprb,-2.0_jprb,1.0_jprb,0.0_jprb,-3.0_jprb,&
		2.0_jprb,10*0.0_jprb,-3.0_jprb,2.0_jprb,2*0.0_jprb,3.0_jprb,-2.0_jprb,&
                6*0.0_jprb,3.0_jprb,-2.0_jprb,2*0.0_jprb,-6.0_jprb,4.0_jprb,2*0.0_jprb,3.0_jprb,-2.0_jprb,&
                0.0_jprb,1.0_jprb,-2.0_jprb,1.0_jprb,5*0.0_jprb,&
		-3.0_jprb,6.0_jprb,-3.0_jprb,0.0_jprb,2.0_jprb,-4.0_jprb,2.0_jprb,9*0.0_jprb,3.0_jprb,-6.0_jprb,&
                 3.0_jprb,0.0_jprb,-2.0_jprb,4.0_jprb,-2.0_jprb,10*0.0_jprb,-3.0_jprb,3.0_jprb,2*0.0_jprb,2.0_jprb,-2.0_jprb,2*0.0_jprb,&
		-1.0_jprb,1.0_jprb,6*0.0_jprb,3.0_jprb,-3.0_jprb,2*0.0_jprb,-2.0_jprb,2.0_jprb,5*0.0_jprb,&
                 1.0_jprb,-2.0_jprb,1.0_jprb,0.0_jprb,-2.0_jprb,4.0_jprb,-2.0_jprb,0.0_jprb,1.0_jprb,-2.0_jprb,1.0_jprb,9*0.0_jprb,-1.0_jprb,2.0_jprb,&
		-1.0_jprb,0.0_jprb,1.0_jprb,-2.0_jprb,1.0_jprb,10*0.0_jprb,1.0_jprb,-1.0_jprb,2*0.0_jprb,&
                -1.0_jprb,1.0_jprb,6*0.0_jprb,-1.0_jprb,1.0_jprb,2*0.0_jprb,2.0_jprb,-2.0_jprb,2*0.0_jprb,-1.0_jprb,1.0_jprb/
	x(1:4)=y
	x(5:8)=y1*d1
	x(9:12)=y2*d2
	x(13:16)=y12*d1*d2
	x=matmul(wt,x)
	c=reshape(x,(/4,4/),order=(/2,1/))
	END SUBROUTINE nrbcucof
