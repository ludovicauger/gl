C     ###### spl f77
      subroutine splvpQ(m,n,p,R,rK,U,DB,Q,Q1)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimq/impQ

C modif VM
      dimension R(n,n-m)
      dimension rK(n,n)
      dimension U(n-m,n-m)
      dimension DB(n-m)
      dimension Q1(n,n)
      dimension Q(n,n)

      dimension Qw1(n-m,n-m)
      dimension Qw2(n-m,n-m)
      nm=n-m

c Calcul de (DB+n*p*I)-1
      sx=0.
C modif VM
      call sset(nm**2,sx,Qw1,1)
      if(imprim.ge.1) write(6,*) ' *** splvpq *** : fin de sset '

      do 10 inm=1,nm
         Qw1(inm,inm)=1./(DB(inm)+n*p)
10    continue

c Calcul de U((DB+n*p*I)-1)U'
      call mxaxmt(U,nm,Qw1,nm,Qw2)
      if(imprim.ge.1) write(6,*) ' *** splvpq *** : fin de mxaxmt '

c Calcul de RU((DB+n*p*I)-1))UR'
      call mxaxmt(R,n,Qw2,nm,Q)
      if(imprim.ge.1) write(6,*) ' *** splvpq *** : fin de mxaxmt '

c Calcul de QK
      call mxmspl(Q,n,rK,n,Q1,n)
      if(imprim.ge.1) write(6,*) ' *** splvpq *** : fin de mxmspl '

c Calcul de I - QK
      do 20 in=1,n
         do 20 jn=1,n
            Q1(in,jn)=-Q1(in,jn)
            if(in.eq.jn)then
               Q1(in,jn)=Q1(in,jn)+1.
            endif
 20   continue

      if(impQ.eq.2)then
         call impmat(Q,n,n,1,n,1,n,' Q ')
         call impmat(Q1,n,n,1,n,1,n,' I - QK ')
      endif

      return
      end
