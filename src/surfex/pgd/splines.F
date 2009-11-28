!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /d10/free/mesonh/sources/splines/splines.f,v $ $Revision: 1.12 $ $Date: 2003/01/16 15:59:28 $
!-----------------------------------------------------------------
!-----------------------------------------------------------------
!-----------------------------------------------------------------
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:53:49 1991
c Modified:     Fri Nov 15 14:54:02 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine eisrs1(n,ar,wr,zr,ierr,work)

c     all eigenvalues and corresponding eigenvectors of a real
c     symmetric matrix
c
      implicit real*8 (a-h,o-z)

      dimension ar(n,n)
      dimension wr(n)
      dimension zr(n,n)
      dimension work(n)

      call tred2(n,ar,wr,work,zr)
      call tql2_2(n,wr,work,zr,ierr)

      return

      end

!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         impmai.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:54:21 1991
c Modified:     Fri Nov 15 14:54:57 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine impmai(a,n,m,i1,i2,j1,j2,nom)

      integer a(n,m)
      character nom *(*)

c Considerant que la ligne fait 80 c , on peut imprimer
c 9 valeurs par ligne en format i8

      nvmax=9

      jj=j2-j1+1
      if(jj.le.nvmax)then
        j01=1
        j02=j2
      else
        j01=j1
        j02=j1+nvmax-1
      endif

      write(6,1000)nom

10    continue
      write(6,2000)(j,j=j01,j02)
      write(6,2001)

      do 20 i=i1,i2
         write(6,3000)i,(a(i,j),j=j01,j02)
20    continue

      j01=j02+1
      if(j01.gt.j2)return
      j02=j01+nvmax-1
      if(j02.gt.j2)j02=j2

      goto 10

1000  format(2(/),' *** matrice ',a10,/)
2000  format(2(/),7x,9(2x,i3,3x))
2001  format(/)
3000  format(1x,i3,3x,9i8)

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         impmat.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:55:23 1991
c Modified:     Fri Nov 15 14:55:31 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine impmat(a,n,m,i1,i2,j1,j2,nom)

      implicit real*8 (a-h,o-z)

      dimension a(n,m)
      character nom *(*)

c Considerant que la ligne fait 80 c , on peut imprimer
c 9 valeurs par ligne en format g8.2

      nvmax=9

      jj=j2-j1+1
      if(jj.le.nvmax)then
        j01=1
        j02=j2
      else
        j01=j1
        j02=j1+nvmax-1
      endif

      write(6,1000)nom

10    continue
      write(6,2000)(j,j=j01,j02)
      write(6,2001)

      do 20 i=i1,i2
         write(6,3000)i,(a(i,j),j=j01,j02)
20    continue

      j01=j02+1
      if(j01.gt.j2)return
      j02=j01+nvmax-1
      if(j02.gt.j2)j02=j2

      goto 10

1000  format(2(/),' *** matrice ',a10,/)
2000  format(2(/),7x,9(2x,i3,3x))
2001  format(/)
3000  format(1x,i3,3x,9g8.2)

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         is_min.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:56:43 1991
c Modified:     Fri Nov 15 14:56:53 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      function is_min(n,sx,incx)

      implicit real*8 (a-h,o-z)

      dimension sx(incx,n)

      is_min=1
      do 100 i=1,n
         if(sx(1,i).lt.sx(1,is_min))is_min=i
 100  continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mtxaxm.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de R(m,m) = At(n,m)B(n,n)A(n,m)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:58:12 1991
c Modified:     Mon Dec  2 17:26:29 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mtxaxm(a,m,b,n,r)

      implicit real*8 (a-h,o-z)

      dimension a(n,m)
      dimension b(n,n)
      dimension r(m,m)

      sx=0.
      call sset(m**2,sx,r,1)

      do 40 i=1,m
         do 30 j=1,n
            rij=0.
            do 10 k=1,n
               rij=rij+b(j,k)*a(k,i)
 10         continue
            do 20 l=1,i
               r(l,i)=r(l,i)+rij*a(j,l)
               r(i,l)=r(l,i)
 20         continue
 30      continue
 40   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mtxm.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de R(m,ip) = At(n,m)B(n,ip)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:59:27 1991
c Modified:     Fri Nov 15 15:02:37 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mtxm(a,m,b,n,r,ip)

      implicit real*8 (a-h,o-z)

      dimension r(m,ip)
      dimension a(n,m)
      dimension b(n,ip)

      do 10 jip=1,ip
        do 10 jm=1,m
          r(jm,jip) = 0.
          do 10 jn=1,n
  10        r(jm,jip) = r(jm,jip) + a(jn,jm) * b(jn,jip)

c     call mxma(a,n,1,b,1,n,r,1,m,m,n,ip)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mtxmt.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de R(m,ip) = At(n,m)Bt(ip,n)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:00:35 1991
c Modified:     Fri Nov 15 15:01:49 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mtxmt(a,m,b,n,r,ip)

      implicit real*8 (a-h,o-z)

      dimension r(m,ip)
      dimension a(n,m)
      dimension b(ip,n)

      do 10 jip=1,ip
        do 10 jm=1,m
          r(jm,jip) = 0.
          do 10 jn=1,n
  10        r(jm,jip) = r(jm,jip) + a(jn,jm) * b(jip,jn)

c     call mxma(a,n,1,b,ip,1,r,1,m,m,n,ip)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxadd.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de C = A + B
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:03:08 1991
c Modified:     Fri Nov 15 15:04:18 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxadd(A,B,C,n,m)

      implicit real*8 (a-h,o-z)

      dimension A(*)
      dimension B(*)
      dimension C(*)

      do 10 i=1,n*m
         C(i)=A(i)+B(i)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxaxmt.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de R(m,m) = A(n,m)B(n,n)At(n,m)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:58:12 1991
c Modified:     Mon Dec  2 17:25:37 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxaxmt(a,m,b,n,r)

      implicit real*8 (a-h,o-z)

      dimension a(m,n)
      dimension b(n,n)
      dimension r(m,m)

      sx=0.
      call sset(m**2,sx,r,1)

      do 40 i=1,m
         do 30 j=1,n
            rij=0.
            do 10 k=1,n
               rij=rij+b(j,k)*a(i,k)
 10         continue
            do 20 l=1,i
               r(l,i)=r(l,i)+rij*a(l,j)
               r(i,l)=r(l,i)
 20         continue
 30      continue
 40   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxidml.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Thu Nov 14 17:22:27 1991
c Modified:     Fri Nov 15 14:25:53 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxidml (a,b,r,i,j)
     
      implicit real*8 (a-h,o-z)

      dimension a(i)
      dimension b(i*j)
      dimension r(i*j)

      if((i.eq.0).or.(j.eq.0)) return

      ib=1
      do 10 k=1,j
         do 10 l=1,i
            r(ib)= b(ib)/a(l)
            ib=ib+1
 10      continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxma.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:06:44 1991
c Modified:     Fri Nov 15 15:07:27 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxma(a,na,iad,b,nb,ibd,c,nc,icd,nar,nac,nbc)

      implicit real*8 (a-h,o-z)

      dimension a(0:iad-1,0:*)
      dimension b(0:ibd-1,0:*)
      dimension c(0:icd-1,0:*)


      do100 i=0,nar-1
        do100 j=0,nbc-1
          c(i*nc,j) = 0.
          do100 k=0,nac-1
100   c(i*nc,j) = c(i*nc,j) + a(i*na,k)*b(k*nb,j)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxmspl.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:05:53 1991
c Modified:     Fri Nov 15 15:06:27 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxmspl(a,nar,b,nac,c,nbc)

      implicit real*8 (a-h,o-z)

      dimension a(nar,nac)
      dimension b(nac,nbc)
      dimension c(nar,nbc)

      sx=0.
      call sset(nar*nbc,sx,c,1)

      do100 i=1,nar
        do100 j=1,nbc
          do100 k=1,nac
100   c(i,j) = c(i,j) + a(i,k)*b(k,j)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxmt.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de R(m,ip) = A(m,n)Bt(ip,n)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:07:43 1991
c Modified:     Fri Nov 15 15:08:54 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxmt(a,m,b,n,r,ip)

      implicit real*8 (a-h,o-z)

      dimension r(m,ip)
      dimension a(m,n)
      dimension b(ip,n)

      do 10 jip=1,ip
        do 10 jm=1,m
          r(jm,jip) = 0.
          do 10 jn=1,n
  10        r(jm,jip) = r(jm,jip) + a(jm,jn) * b(jip,jn)

c     call mxma(a,1,m,b,ip,1,r,1,m,m,n,ip)

      return
      end
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxntr.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Transfert de -A dans C
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:09:21 1991
c Modified:     Fri Nov 15 15:10:13 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxntr(A,C,n)

      implicit real*8 (a-h,o-z)

      dimension A(n,n)
      dimension C(n,n)

      do 10 j=1,n
       do 10 i=1,n
         C(i,j)=-A(i,j)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         mxsub.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de C = A - B
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:10:32 1991
c Modified:     Fri Nov 15 15:11:37 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine mxsub(A,B,C,n,m)

      implicit real*8 (a-h,o-z)

      dimension A(n*m)
      dimension B(n*m)
      dimension C(n*m)

      do 10 i=1,n*m
         C(i)=A(i)-B(i)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         s1i1dds.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation,
c  sur une grille reguliere, et pour une spline 1D
c
c  ENTREE :
c
c        n       : entier : nombre de points de mesure
c        x       : reel   : tableau (n) des coordonnees des points
c        Ds      : reel   : tableau (n) des ponderations des mesures :
c                           s2(i) = Ds(i)**2 * s2
c        nord    : entier : ordre de la spline
c        m       : entier : nombre de monomes de la solution : nord
c        p       : reel   : valeur du parametre de lissage
c        x0      : reel   : abcisse de l'origine de la grille
c        x1      : reel   : abcisse de l'extremite de la grille
c        n1      : entier : nombre de points suivant le premier axe
c
c  SORTIE :
c
c        ze      : reel   : tableau (n1) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        xe      : reel   : tableau (2*n1*n2) des coordonnees des points
c                           de la grille
c        we      : reel   : tableau (3*n+m)
c        iW      : entier : tableau (nd*m)
c        W       : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Thu Oct 10 17:02:31 1991
c Modified:     Fri Dec 20 11:24:07 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine s1i1dds(n,x,Ds,nord,m,p,x0,x1,n1,ze,xe,we,iW,W)

      parameter (nd=1)
      
      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension Ds(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)
      dimension x01(1)
      dimension x11(1)

c Generation de la grille
      x01(1)=x0
      x11(1)=x1
      call splg1d(nd,x01,x11,n1,xe)

c Evaluation de la spline
      call spl1ids(n,x,Ds,nord,m,p,n1,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         s2i2dds.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation,
c  sur une grille reguliere, et pour une spline 2D
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (2,n) des coordonnees des points
c        G     : reel   : tableau (2,2) des coefficients d'echelles
c        Ds    : reel   : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i)**2 * s2

c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c        p     : reel   : valeur du parametre de lissage
c        x0    : reel   : tableau (2) des coordonnees de l'origine
c                         de la grille
c        x1    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le premier axe
c        x2    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le deuxieme axe
c        n1    : entier : nombre de points suivant le premier axe
c        n2    : entier : nombre de points suivant le deuxieme axe
c
c  SORTIE :
c
c        ze    : reel   : tableau (n1*n2) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        xe    : reel   : tableau (2*n1*n2) des coordonnees des points
c                         de la grille
c        we    : reel   : tableau (3*n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:24:29 1991
c Modified:     Fri Dec 20 11:25:46 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine s2i2dds(n,x,G,Ds,nord,m,p,x0,x1,x2,n1,n2,ze,xe
     $     ,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension Ds(*)
      dimension G(nd,nd)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

c Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

c Evaluation de la spline
      ne=n1*n2
      call spl2ids(n,x,G,Ds,nord,m,p,ne,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         sscopy.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:11:56 1991
c Modified:     Fri Nov 15 15:12:44 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine sscopy(n,a,ia,b,ib)

      implicit real*8 (a-h,o-z)

      dimension a(0:(n-1)*ia)
      dimension b(0:(n-1)*ib)

      j = 0
      k = 0

      do 100 i=1,n
         b(j) = a(k)
         j = j+ib
         k = k + ia
100   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         smxinv.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:14:00 1991
c Modified:     Mon Dec  2 15:18:13 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine smxinv (a,ndim,ifail)

      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      dimension a(*)
      dimension index(nmax)
      dimension ri(nmax)

c Controle du nombre de points
      if(ndim.gt.nmax)then
         print 1000,nmax
         return
      endif

      ifail=0
      n=ndim
      np1=n+1
         do 10 i=1,n
   10 index(i)=1
c
         do 80 i=1,n
c
c--                find pivot
      pivot=0.
      jj=1
         do 20 j=1,n
      if (index(j).eq.0) go to 19
      elm=abs (a(jj))
      if (elm.le.pivot) go to 19
      pivot=elm
      k=j
      kk=jj
   19 jj=jj+np1
   20 continue
      index(k)=0
      if(pivot.eq.0.) go to 100
      pivot=-a(kk)
c
c--                elimination
      kj=k
      np=n
c
         do 70 j=1,n
      if (j-k) 34,30,34
c
   30 a(kj)=1./pivot
      ri(j)=0.
      np=1
      go to 70
c
   34 elm=-a(kj)
   40 ri(j)=elm/pivot
      if (elm.eq.0.) go to 50
c
      jl=j
         do 45 l=1,j
      a(jl)=a(jl)+elm*ri(l)
   45 jl=jl+n
c
   50 a(kj)=ri(j)
c
   70 kj=kj+np
c
   80 continue
c
c--                change the sign and provisional fill-up
      ij0=1
      ji0=1
         do 95 i=1,n
      ij=ij0
      ji=ji0
c
         do 90 j=1,i
      a(ij)=-a(ij)
      a(ji)=a(ij)
      ij=ij+n
      ji=ji+1
   90 continue
c
      ij0=ij0+1
      ji0=ji0+n
   95 continue
      return
c
c--                failure return
  100 ifail=1

      return

 1000 format(' *** smxinv *** : nombre de points > ',i5)

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         sp0cvq.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  calcul des coefficients d'une spline multi-dimensionnelle
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (nd,n) des coordonnees des points
c     G      :  reel    : tableau (nd,nd) des coefficients de
c                         la distance entre 2 points
c     z      :  reel    : tableau (n) des mesures
c     Ds     :  reel    : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i)**2 * s2
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c     lissage:  entier  : parametre controlant le lissage des mesures :
c
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante
c                             du parametre de lissage est rendue dans P.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen aux stations est rendu
c                             dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c     lordre :  entier  : 0 : pas de recherche de l'ordre optimal
c                         1 : recherche de l'ordre optimal rendu dans nord
c     iopt   :  entier  : 0 : premier calcul de la spline
c                         1 : deuxieme calcul de la spline pour un meme
c                             ensemble de points mais des mesures differentes
c
c  SORTIE :
c
c     c      :  reel    : tableau(n+m) des coefficients de la spline
c
c     irep   : integer  : compte-rendu :
c                          0 : OK
c                         -1 : parametre incorrect ou points mal disposes
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*m)
c
c               en sortie : iE      : exposants des monomes
c
c     W      :  reel    : tableau (7*n**2)
c
c               en sortie : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs propres  de R'KR
c                           w       : U'R'z
c                           Q       : R*((R'KR+n*p*I)-1)*R'
c                           (I - QK)
c
c  EXTERNAL :
c
c     splT   : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                           Calcul de la matrice Tm des monomes.
c     splK   : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                           Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:21:14 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine sp0cvQ(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $     ,c,irep,iW,W,splT,splK)

      parameter (ndmax=4)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension c(n+m)
      dimension iW(nd,m)
      dimension W(7*n*n)

      external splT,splK

c Test des differents parametres
      if(nord.lt.1)then
         write(6,1000)
         goto 10
      else if(m.lt.0)then
         write(6,2000)
         goto 10
      else if(n.lt.m)then
         write(6,3000)
         goto 10
      else if(s2.lt.0.)then
         write(6,4000)
         goto 10
      else if(p.lt.0.)then
         write(6,5000)
c         goto 10
      else if((lissage.lt.0.or.lissage.gt.3).and.lissage.ne.10)then
         write(6,6000)
         goto 10
      else if(lordre.lt.0.or.lordre.gt.1)then
         write(6,7000)
         goto 10
      else if(iopt.lt.0.or.iopt.gt.1)then
         write(6,8000)
         goto 10
      endif
      goto 20

 10   continue
      irep=-1
      return

c Determination de nord opt ou de p pot
 20   continue
      if(      lordre.eq.1
     $     .or.lissage.eq.1.or.lissage.eq.10
     $     .or.lissage.eq.2)then
         call sp0nop(nord,nd,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $        ,irep,iW,W,splT,splK)
      else if(lissage.eq.0)then
         p=0.
      endif

      if(lissage.eq.0.or.lissage.eq.3.or.lordre.eq.1)then

         if(iopt.eq.0)then

c       Calcul de la matrice R des vecteurs propres de I-Tm*((Tm'*Tm)-1)*Tm'
            call spl0R(nd,nord,m,n,x,Ds,irep,iW,W,splT)
            if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0R'
            if(irep.ne.0) return

c       Calcul de la matrice U des vecteurs propres de R'*K*R
            call spl0U(nd,nord,m,n,x,G,W,splK)
            if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0U'

         endif

c     Calcul de w
         call spl0w(m,n,z,W)
         if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0w'

c     Calcul de s2 pour lissage=3
         if(lissage.eq.3)then
            call spl0rs(m,n,p,s2,W)
         endif

      endif

c Calcul de Q
      call sp0vpQ(m,n,p,W)
      if(imprim.eq.1) print *,' *** sp0cvq *** : fin de sp0vpQ'

c Calcul des coefficients c et d
      call spl0c(nd,nord,m,n,x,G,z,Ds,c,iW,W,splT,splK)
      if(imprim.eq.1) print *,' *** sp0cvq *** : fin de spl0c'

      return

 1000 format(' *** sp0cvq *** : nord < 1')
 2000 format(' *** sp0cvq *** : m < 0 ')
 3000 format(' *** sp0cvq *** : n < m ')
 4000 format(' *** sp0cvq *** : s2 < 0')
 5000 format(' *** sp0cvq *** : p < 0 ')
 6000 format(' *** sp0cvq *** : lissage < 0 ou > 3')
 7000 format(' *** sp0cvq *** : lordre < 0 ou > 1')
 8000 format(' *** sp0cvq *** : iopt <0 ou > 1')

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         sp0nop.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Determination de l'ordre optimal au sens de la Validation Croisee
c
c  ENTREE :
c
c     nord   :  entier  : ordre de la spline / ordre opt (sortie)
c     nd     :  entier  : dimension de l'espace
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (nd,n) des coordonnees des points
c     Ds     :  reel    : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i)**2 * s2
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c     lissage:  entier  : parametre controlant le type de lissage
c     lordre :  entier  : 1 : recherche de l'ordre optimal
c     iopt   :  entier  : 0 : premier appel de la spline
c                         1 : deuxieme appel de la spline pour un meme
c                             ensemble de points mais des mesures differentes
c
c  SORTIE :
c
c     irep   :  entier  : compte-rendu :
c
c                          0 : OK
c                        < 0 : probleme
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*mmax)
c     W      :  reel    : tableau (7*n**2)
c
c             en entree : (Tm'Tm)-1 Tm'
c                         R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                         K
c                         U       : vecteurs propres de R'KR
c                         DB      : valeurs  propres de R'KR
c                         w       : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:08:22 1991
c Modified:     Tue Dec  3 10:57:59 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine sp0nop(nordopt,nd,m,n,x,G,z,Ds,s2,p,lissage,lordre
     $     ,iopt,irep,iW,W,splT,splK)

      parameter (nordmax=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension iW(nd,m)
      dimension W(7*n*n)
      dimension Vm(nordmax)
      dimension s2save(nordmax)
      dimension psave(nordmax)
      dimension msave(nordmax)

      external splT,splK

      if(lordre.eq.0)then

c        Recherche de p seulement avec nord fixe
c        ---------------------------------------

         if(iopt.eq.0)then

            call spl0R(nd,nordopt,m,n,x,Ds,irep,iW,W,splT)
            call spl0U(nd,nordopt,m,n,x,G,W,splK)

         endif

         call spl0w(m,n,z,W)
         call spl0p(nd,m,n,s2,p,lissage,irep,W)

      else

c        Recherche de nordopt et popt
c        ----------------------------

         nordmi=nd/2 + 1
         nordma=nordmax

c        Calcul de l'ordre maximal pour le nombre de points n
10       continue
         call splm(nd,nord,m)
         if(n.gt.m)then
            nord=nord+1
            goto 10
         endif
         if(nord.lt.nordmax)nordma=nord

c        Calcul de Vm pour les differents ordre
         do 100 nord=nordmi,nordma
            call splm(nd,nord,m)
            call spl0R(nd,nord,m,n,x,Ds,irep,iW,W,splT)
            call spl0U(nd,nord,m,n,x,G,W,splK)
            call spl0w(m,n,z,W)
            call spl0p(nd,m,n,s2,p,lissage,irep,W)
            s2save(nord)=s2
            psave(nord)=p
            if(irep.eq.0)then
               call spl0V(m,n,p,Vm(nord),W)
               write(6,1000)nord,p,Vm(nord)
            else
               if(nord.eq.nordmi)then
                  nordopt=nord
                  return
               else
                  nordm=nord-1
                  irep=0
                  goto 200
               endif
            endif
100      continue
         nordm=nordma

c        Recherche de l'ordre optimal
200      Vmmin=1.e200
         do 300 nord=nordmi,nordm
            if(Vm(nord).lt.Vmmin)then
               Vmmin=Vm(nord)
               nordopt=nord
               m=msave(nord)
               s2=s2save(nord)
               p=psave(nord)
            endif
300      continue
         write(6,2000)nordopt
      endif

1000  format(' *** cnord *** : nord = ',i5,' p = ',g15.5,' Vm = ',g15.5)
2000  format(' *** cnord *** : ordre optimal = ',i5)

      return

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         sp0vpq.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la matrice Q = R*(R'KR+N*P*I)-1*R', apres avoir calcule les
c  valeurs propres de R'KR.
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     p     : reel    : valeur du parametre de lissage
c
c  ZONE DE TRAVAIL :
c
c     W     : reel    : tableau (7*n**2)
c
c             en entree : (Tm'Tm)-1 Tm'
c                         R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                         K
c                         U       : vecteurs propres de R'KR
c                         DB      : valeurs  propres de R'KR
c                         w       : U'R'z
c
c             en sortie : (Tm'Tm)-1 Tm'
c                         R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                         K
c                         U       : vecteurs propres de R'KR
c                         DB      : valeurs  propres de R'KR
c                         w       : U'R'z
c                         Q       : RU*(DB+n*p*I)-1*UR'
c                         (I-QK)
c
c                         rn
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:34:48 1991
c Modified:     Wed Dec 18 17:07:31 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine sp0vpQ(m,n,p,W)

      implicit real*8 (a-h,o-z)

      common/splirn/imprn

      dimension W(7*n*n)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+n**2
      m9=m8+n**2
      call splvpQ(m,n,p,W(m2:m3-1),W(m3:m4-1),W(m4:m5-1)
     $ ,W(m5:m6-1),W(m7:m8-1),W(m8:m9-1))

c Calcul du coefficient de normalisation
      m9=m8+n**2
      m10=m9+n
      call splbvm(m,n,W(m5),W(m6),p,W(m10))
      if(imprn.eq.1)then
         print *,' *** sp0vpq *** : rn = ',W(m10)
      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spb2e2d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d une spline 2d par blocs sur une grille reguliere.
c
c  ENTREE :
c
c     nord   : entier : ordre de la spline
c     m      : entier : nombre de monomes
c     G      : reel   : tableau (nd,nd) des coefficients d echelles
c     nsdi   : entier : nombre de partitions en x
c     nsdj   : entier : nombre de partitions en y
c     c      : reel   : tableau (nmax+mmax), avec nmax=2000
c                       et mmax=nordmax*(nordmax+1)/2 avec nordmax=2
c     x0     : reel   : tableau (2) des coordonnees de l origine
c                       de la grille
c     x1     : reel   : tableau (2) des coordonnees de l extremite
c                       de la grille suivant le premier axe
c     x2     : reel   : tableau (2) des coordonnees de l extremite
c                       de la grille suivant le deuxieme axe
c     n1     : entier : nombre de points suivant le premier axe
c     n2     : entier : nombre de points suivant le deuxieme axe
c
c  SORTIE :
c 
c     ze     : reel   : tableau (n1*n2) des evaluations
c     
c  ZONE DE TRAVAIL :
c
c     xe     : reel   : tableau (2*n1*n2) des coordonnees des points
c                       de la grille
c     we     : reel   : tableau (nmax+3*mmax)
c     iW     : entier : tableau (2*mmax)
c     W      : reel   : tableau (5*nmax**2)
c
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:25:39 1991
c Modified:     Tue Sep 17 09:30:54 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spb2e2d(nord,m,G,nsdi,nsdj,c,x0,x1,x2,n1,n2,ze,xe
     $ ,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension G(nd,*)
      dimension c(*)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

* Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

* Evaluation de la spline
      ne=n1*n2
      call splb2e(nord,m,G,nsdi,nsdj,c,ne,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0bvm.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c
c Description:  
c
c  calcul du coefficient de normalisation de la fonction de structure
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     bn    : reel    : valeur du parametre de normalisation
c
c  ZONE DE TRAVAIL :
c
c     W     : reel    : tableau
c
c Author:       Gerald Desroziers
c Created:      Thu Apr  4 16:21:32 1991
c Modified:     Wed Dec 18 17:09:01 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0bvm(m,n,p,bn,W)

      implicit real*8 (a-h,o-z)

      dimension W(*)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      call splbvm(m,n,W(m5),W(m6),p,bn)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0c.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des coefficients c et d
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (nd,n) des coordonnees des points
c     G      :  reel    : tableau (nd,nd) des coefficients de la
c                         distance entre 2 points
c     z      :  reel    : tableau (n) des mesures
c     Ds     :  reel    : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i)**2 * s2
c     p      :  reel    : valeur du parametre de lissage
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*m)
c
c               en entree : iE      : exposants des monomes
c
c     W      :  reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs  propres de R'KR
c                           w       : U'R'z
c                           Q       : R*((R'KR+n*p*I)-1)*R'
c                           (I-QK)
c
c  EXTERNAL :
c
c     splT   : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                           Calcul de la matrice Tm des monomes.
c     splK   : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                           Calcul de la matrice K.
c
c  SORTIE :
c
c     c      :  reel    : tableau (n+m) des coefficients de la spline
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:50:01 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0c(nd,nord,m,n,x,G,z,Ds,c,iW,W,splT,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension c(n+m)
      dimension iW(nd,m)
      dimension W(7*n*n)

      external splT,splK

c     Calcul de c et d
      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+n**2
      m9=m8+n**2
      m10=m9+n
      call splc(nd,nord,m,n,x,G,z,Ds,iW
     $     ,W(m1:m2-1),W(m3:m4-1),W(m7:m8-1),W(m9:m10-1)
     $     ,c,splT,splK)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la derivee d'une spline
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (nd,n) des coordonnees des points
c     G      :  reel    : tableau (nd,nd) des coefficients de la
c                         distance entre 2 points
c     c      :  reel    : tableau(n+m) des coefficients
c     idx    :  entier  : indice de la coordonnee suivant laquelle on derive
c     ne     :  entier  : nombre de points a evaluer
c     xe     :  reel    : tableau(nd,ne) des coordonnees des points
c
c  SORTIE :
c
c     ze     :  reel    : tableau (ne) contenant les valeurs de
c                         de la derivee
c
c  ZONES DE TRAVAIL :
c
c     we     :  reel    : tableau (n+m)
c     iW     :  entier  : tableau (nd*m)
c
c               en entree : iE      : exposants des monomes
c
c     W      :  reel    : tableau (7*n**2)
c
c  EXTERNAL :
c
c     splTdx : subroutine : de la forme splTdx(nd,m,n,x,iW,idx,T)
c                           Calcul de la matrice derivee de Tm.
c     splKdx : subroutine : de la forme splKdx(nd,nord,n,x,n,x,G,idx,K)
c                           Calcul de la matrice derivee de K.
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:09:57 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0d(nd,nord,m,n,x,G,c,idx,ne,xe,ze,we,iW,W
     $     ,splTdx,splKdx)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,*)
      dimension c(*)
      dimension xe(*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splTdx,splKdx

      call spld(nd,nord,m,n,x,G,c,idx,ne,xe,ze,iW,we,splTdx,splKdx)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0e.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  evaluation de la spline
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (nd,n) des coordonnees des points
c     G      :  reel    : tableau (nd,nd) des coefficients de la
c                         distance entre 2 points
c     c      :  reel    : tableau (n+m) des coefficients
c     ne     :  entier  : nombre de points a evaluer
c     xe     :  reel    : tableau (nd,ne) des coordonnees des points
c
c  SORTIE :
c
c     ze     :  reel    : tableau (ne) contenant les valeurs de
c                         de la spline
c
c  ZONES DE TRAVAIL :
c
c     we     :  reel    : tableau (n+m)
c     iW     :  entier  : tableau (nd*m)
c
c               en entree : iE      : exposants des monomes
c
c     W      :  reel    : tableau (7*n**2)
c
c  EXTERNAL :
c
c     splT   : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                           Calcul de la matrice Tm.
c     splK   : subroutine : de la forme splKdx(nd,nord,n,x,n,x,G,K)
c                           Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:11:33 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0e(nd,nord,m,n,x,G,c,ne,xe,ze,we,iW,W,splT,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,*)
      dimension c(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

      call sple(nd,nord,m,n,x,G,c,ne,xe,ze,iW,we,splT,splK)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0i.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de l'indicateur d'erreur d'estimation
c
c  ENTREE :
c
c     nd      :  entier  : dimension de l'espace
c     nord    :  entier  : ordre de la spline
c     p       :  reel    : valeur du parametre de lissage
c     m       :  entier  : nombre de monomes
c     n       :  entier  : nombre de mesures
c     x       :  reel    : tableau (nd,n) des coordonnees des points
c     G       :  reel    : tableau (nd,nd) des coefficients de la
c     Ds      :  reel    : tableau (n) des ponderations des mesures :
c                          s2(i) = Ds(i)**2 * s2
c                          distance entre 2 points
c     ne      :  entier  : nombre de points a evaluer
c     xe      :  reel    : tableau(nd,ne) des coordonnees des points
c
c  SORTIE :
c
c     ri      :  reel    : tableau (ne) contenant les valeurs de
c                          l'indicateur d'erreur d'estimation
c
c  ZONES DE TRAVAIL :
c
c     iW      :  entier  : tableau (nd*m)
c
c               en entree : iE      : exposants des monomes
c
c     W       :  reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs  propres de R'KR
c                           w       : U'R'z
c                           Q       : R*((R'KR+n*p*I)-1)*R'
c                           (I-QK)
c
c                           rn
c
c     we      :  reel    : tableau (3*n+m)
c
c               en sortie : we(1)   : tableau (n,ne) des coefficients ck
c
c  EXTERNAL :
c
c     splT    : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                           Calcul de la matrice Tm des monomes.
c     splK    : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                           Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Thu Oct 10 16:48:15 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0i(nd,nord,p,m,n,x,G,Ds,ne,xe,ri
     $     ,we,iW,W,splT,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension Ds(*)
      dimension G(nd,*)
      dimension xe(nd,*)
      dimension ri(*)
      dimension we(*)
      dimension iW(nd,*)
      dimension W(*)

      external splT,splK

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+n**2
      m9=m8+n**2
      m10=m9+n

      me1=1
      me2=me1+n*ne
      me3=me2+n*ne
      me4=me3+n*ne

      call spli(nd,nord,p,m,n,x,G,Ds,ne,xe,iW
     $ ,W(m1),W(m3),W(m7),W(m8),W(m10),ri
     $ ,we(me1),we(me2),we(me3),we(me4),splT,splK)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0p.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Determination du parametre de lissage p
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c
c     lissage:  entier  :
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante
c                             du parametre de lissage est rendue dans S2.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen aux stations est rendu
c                             dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c  ENTREE / SORTIE :
c
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     irep   :  entier  : compte-rendu :
c
c                          0 : OK
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c  ZONES DE TRAVAIL :
c
c     W      :  reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           Db      : valeurs propres  de R'KR
c                           w       : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:12:59 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0p(nd,m,n,s2,p,lissage,irep,W)

      implicit real*8 (a-h,o-z)

      dimension W(*)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      call splp(nd,m,n,s2,p,lissage,W(m5),W(m6),irep)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0r.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des vecteurs propres de I - Tm c ((Tm'*Tm)-1) c Tm'
c
c  ENTREE :
c
c        nd    : entier : dimension de l'espace
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes
c        n     : entier : nombre de mesures
c        x     : reel   : tableau (nd,n) des coordonnees des points
c        Ds    : reel   : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i) * s2
c
c  SORTIE :
c
c        irep  : entier  : compte-rendu :
c                           0 : OK
c                          -1 : points mal disposes ( valeurs propres < 0 )
c
c  ZONES DE TRAVAIL :
c
c        iW    : entier : zone de travail (nd*m)
c
c                en sortie : iE  : exposants des monomes
c
c        W     : reel   : tableau (7*n**2)
c
c                en sortie : (Tm'Tm)-1 Tm'
c                            R
c
c  EXTERNAL :
c
c        splT  : external : de la forme splT(nd,m,n,x,Ds,iW,T)
c                             Calcul de la matrice T des monomes.
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 14:03:47 1991
c Modified:     Fri Dec 20 11:30:03 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0R(nd,nord,m,n,x,Ds,irep,iW,W,splT)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension Ds(n)
      dimension iW(nd,m)
      dimension W(7*n*n)

      external splT

c Calcul des vecteurs propres R
      nm=n-m
      m1=1
      m2=m1+n*m
      m3=m2+m**2
      m4=m3+n**2
      m5=m4+n**2
      m6=m5+n
      call splR(nd,nord,m,n,x,Ds,iW,
     $     W(m1:m2-1),W(m2:m3-1),W(m3:m4-1),W(m4:m5-1),W(m2:m2+nm*n-1),
     $     W(m2:m2+n-1),irep,W(m5:m6-1),splT)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0rs.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la fonction Rs(p)
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     Rs    : reel    : valeur de la fonction de Reinsch
c
c  ZONE DE TRAVAIL :
c
c     W     : reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs  propres de R'KR
c                           w       : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Fri Jun 21 11:47:35 1991
c Modified:     Wed Dec  4 17:14:06 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0Rs(m,n,p,Rs,W)

      implicit real*8 (a-h,o-z)

      dimension W(7*n*n)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      call splRs(m,n,W(m5:m6-1),W(m6:m7-1),p,Rs)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0rs1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la fonction de Reinsch, pour un ensemble de points.
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     nord   :  entier  : ordre de la spline
c     p0     :  reel    : valeur minimale du parametre de lissage
c     p1     :  reel    : valeur maximale du parametre de lissage
c     n1     :  reel    : nombre de points d'evaluation de la fonction
c
c  SORTIE :
c
c     Rs     :  reel    : tableau(n1) contenant les evaluations de la fonction
c
c  ZONE DE TRAVAIL :
c
c     xp     :  reel    : tableau (n1) contenant, en sortie, les valeurs de p,
c                         pour lesquelles la fonction a ete evaluee.
c
c     W      :  reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs  propres de R'KR
c                           w       : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:13:01 1991
c Modified:     Wed Dec  4 17:14:31 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0Rs1(nd,nord,m,n,p0,p1,n1,Rs,xp,W)

      implicit real*8 (a-h,o-z)

      dimension Rs(*)
      dimension xp(*)
      dimension W(*)

c Evaluation de la fonction
      ip0=int(log(p0))
      ip1=int(log(p1))
      npi=n1/(ip1-ip0)
      npok=npi*(ip1-ip0)

      do 20 ip=ip0,ip1-1
         do 10 ipp=1,npi
            dp=1./(npi-1)
            p=exp(ip + (ipp-1)*dp)
            inp=(ip-ip0)*npi+ipp
            xp(inp)=p
            call spl0Rs(m,n,p,Rs(inp),W)
10       continue
20    continue

      do 30 ip=inp+1,n1
          xp(ip)=p
          Rs(ip)=Rs(inp)
30    continue
      
      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0u.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la matrice U des vecteurs propres de R'*K*R
c
c
c  ENTREE :
c
c     nd    : entier  : dimension de l'espace
c     nord  : entier  : ordre de la spline
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     x     : reel    : tableau (nd,n) des coordonnees des points
c     G     : reel    : tableau (nd,nd) des coefficients de
c                       la distance entre 2 points
c
c  ZONE DE TRAVAIL :
c
c     W     :  reel   : tableau (7*n**2)
c
c              en entree : (Tm'Tm)-1 Tm'
c                          R      : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c
c              en sortie : (T'm*Tm)-1 Tm'
c                          R
c                          K
c                          U      : vecteurs propres de R'KR
c                          DB     : valeurs  propres de R'KR
c
c  EXTERNAL :
c
c     splK  : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                          Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 14:46:07 1991
c Modified:     Wed Dec  4 17:14:48 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0U(nd,nord,m,n,x,G,W,splK)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension W(7*n*n)

      external splK

      data imprim/0/

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm**2
      m7=m6+nm
      m8=m7+nm

c Calcul de DB et U
      call splU(nd,nord,m,n,x,G,W(m2:m3-1),W(m3:m4-1),W(m4:m5-1)
     $     ,W(m5:m6-1),W(m6:m7-1),W(m7:m8-1)
     $     ,splK)

c Transfert de U en W(m4)
      call sscopy(nm**2,W(m5),1,W(m4),1)

c Transfert de DB en W(m5)
      call sscopy(nm,W(m6),1,W(m5),1)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0v.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la fonction Vm(p)
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     Vm    : reel    : valeur de la fonction de Wahba
c
c  ZONE DE TRAVAIL :
c
c     W     : reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs  propres de R'KR
c                           w       : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Fri Jun 21 11:53:01 1991
c Modified:     Wed Dec  4 17:15:06 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0V(m,n,p,Vm,W)

      implicit real*8 (a-h,o-z)

      dimension W(*)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      call splV(m,n,W(m5),W(m6),p,Vm)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0vm1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la fonction de Wahba, pour un ensemble de points.
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     nord   :  entier  : ordre de la spline
c     p0     :  reel    : valeur minimale du parametre de lissage
c     p1     :  reel    : valeur maximale du parametre de lissage
c     n1     :  reel    : nombre de points d'evaluation de la fonction
c
c  SORTIE :
c
c     Vm     :  reel    : tableau(n1) contenant les evaluations de la fonction
c
c  ZONE DE TRAVAIL :
c
c     xp     :  reel    : tableau (n1) contenant, en sortie, les valeurs de p,
c                         pour lesquelles la fonction a ete evaluee.
c
c     W      :  reel    : tableau (7*n**2)
c
c               en entree : (Tm'Tm)-1 Tm'
c                           R       : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                           K
c                           U       : vecteurs propres de R'KR
c                           DB      : valeurs  propres de R'KR
c                           w       : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:14:23 1991
c Modified:     Wed Dec  4 17:15:25 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0Vm1(nd,nord,m,n,p0,p1,n1,Vm,xp,W)

      implicit real*8 (a-h,o-z)

      dimension Vm(*)
      dimension xp(*)
      dimension W(*)

c Evaluation de la fonction
      ip0=int(log(p0))
      ip1=int(log(p1))
      npi=n1/(ip1-ip0)
      npok=npi*(ip1-ip0)

      do 20 ip=ip0,ip1-1
         do 10 ipp=1,npi
            dp=1./(npi-1)
            p=exp(ip + (ipp-1)*dp)
            inp=(ip-ip0)*npi+ipp
            xp(inp)=p
            call spl0V(m,n,p,Vm(inp),W)
10       continue
20    continue

      do 30 ip=inp+1,n1
          xp(ip)=p
          Vm(ip)=Vm(inp)
30    continue
      
      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl0w.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c
c Description:  
c
c  Calcul du vecteur U'R'z
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     z     : reel    : tableau (n) des mesures
c
c  ZONE DE TRAVAIL :
c
c     W     :  reel   : tableau de dimension 7*n**2
c
c              en entree : (Tm'Tm)-1 Tm'
c                          R      : vecteurs propres de I-Tm*((Tm'Tm)-1)Tm'
c                          K
c                          U      : vecteurs propres de R'KR
c                          DB     : valeurs  propres de R'KR
c
c              en sortie : (Tm'Tm)-1 Tm'
c                          R
c                          K
c                          U      : vecteurs propres de R'KR
c                          DB     : valeurs  propres de R'KR
c                          w      : U'R'z
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 14:59:08 1991
c Modified:     Tue Dec  3 14:10:31 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl0w(m,n,z,W)

      implicit real*8 (a-h,o-z)

      dimension z(n)
      dimension W(7*n*n)

      nm=n-m
      m1=1
      m2=m1+m*n
      m3=m2+n*nm
      m4=m3+n**2
      m5=m4+nm**2
      m6=m5+nm
      m7=m6+nm
      m8=m7+nm
      call splw(m,n,z,W(m2:m3-1),W(m4:m5-1),W(m6:m7-1),W(m7:m8-1))

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1c.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des coefficients d'une spline mono-dimensionnelle .
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (n) des coordonnees des points
c     z      :  reel    : tableau (n) des mesures
c
c     lissage:  entier  : parametre controlant le lissage des mesures :
c
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante
c                             du parametre de lissage est rendue dans P.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P. La valeur correspondante de la
c                             variance de mesure est rendue dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c     lordre :  entier  : 0 : pas de recherche de l'ordre optimal
c                         1 : recherche de l'ordre optimal rendu dans nord
c
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes de la solution : nord
c     iopt   :  entier  : 0 : premier calcul de la spline
c                         1 : deuxieme calcul de la spline pour un meme
c                             ensemble de points mais des mesures differentes
c
c  SORTIE :
c
c     c      :  reel    : tableau(n+m)
c                         des coefficients de la spline
c
c     irep   :  entier  : compte-rendu :
c                          0 : OK
c                         -1 : parametre incorrect ou points mal disposes
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*m)
c     W      :  reel    : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Tue Oct 15 11:34:24 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1c(n,x,z,lissage,s2,p,lordre,nord,m,iopt,c,irep
     $     ,iW,W)

      parameter (nd=1)
      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      common/splds/Ds(nmax)

      dimension x(nd,*)
      dimension G(nd)
      dimension z(*)
      dimension c(*)
      dimension W(*)
      dimension iW(*)

      external splT,splK

      data G/1./

c Test sur le nombre de points
      if(n.gt.nmax)then
         print 1000,nmax
         return
      endif

c Constitution de la matrice de ponderations Ds
      do 10 in=1,n
         Ds(in)=1.
10    continue

c Appel de sp0cvQ
      call sp0cvq(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $ ,c,irep,iW,W,splT,splK)

      return

 1000 format(' *** spl1c *** : nombre de points >',i5)

      end

!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1cds.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des coefficients d'une spline mono-dimensionnelle .
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (n) des coordonnees des points
c     z      :  reel    : tableau (n) des mesures
c     Ds     :  reel    : tableau (n) des ponderations des erreurs de mesure :
c                         s2(i) = Ds(i)**2 * s2
c
c     lissage:  entier  : parametre controlant le lissage des mesures :
c
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante
c                             du parametre de lissage est rendue dans P.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P. La valeur correspondante de la
c                             variance de mesure est rendue dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c     lordre :  entier  : 0 : pas de recherche de l'ordre optimal
c                         1 : recherche de l'ordre optimal rendu dans nord
c
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c     iopt   :  entier  : 0 : premier calcul de la spline
c                         1 : deuxieme calcul de la spline pour un meme
c                             ensemble de points mais des mesures differentes
c
c  SORTIE :
c
c     c      :  reel    : tableau(n+m)
c                         des coefficients de la spline
c
c     irep   :  entier  : compte-rendu :
c                          0 : OK
c                         -1 : parametre incorrect ou points mal disposes
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*m)
c     W      :  reel    : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Sep 27 15:23:13 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1cds(n,x,z,Ds,lissage,s2,p,lordre,nord,m,iopt,c
     $     ,irep,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension z(*)
      dimension Ds(*)
      dimension c(*)
      dimension W(*)
      dimension iW(*)

      external splT,splK

      data G/1./

c Appel de sp0cvQ
      call sp0cvq(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $ ,c,irep,iW,W,splT,splK)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la derivee d'une spline mono-dimensionnelle
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (n) des coordonnees des points
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution : nord
c        c     : reel   : tableau (n+m) des coefficients
c        ne    : entier : nombre de points a evaluer
c        xe    : reel   : tableau (ne) des coordonnees des points
c
c  SORTIE :
c
c        ze    : reel   : tableau (ne) des evaluations de la derivee
c
c  ZONE DE TRAVAIL :
c
c        We    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:38:17 1991
c Modified:     Tue Dec  3 10:46:03 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1d(n,x,nord,m,c,ne,xe,ze,we,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splTdx,splKdx

      data G/1./

c     Evaluation de la derivee
      idx=1
      do 10 ine=1,ne
         call spl0d(nd,nord,m,n,x,G,c,idx,1,xe(1,ine),ze(ine)
     $   ,we,iW,W,splTdx,splKdx)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1d1d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la derivee d'une spline mono-dimensionnelle,
c  sur une grille reguliere
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (n) des coordonnees des points
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution : nord
c        c     : reel   : tableau (n+m) des coefficients
c        x0    : reel   : abcisse de l'origine de la grille
c        x1    : reel   : abcisse de l'extremite de la grille
c        n1    : entier : nombre de points suivant le premier axe
c
c  SORTIE :
c
c        ze    : reel   : tableau (n1) des evaluations de la derivee
c
c  ZONE DE TRAVAIL :
c
c        xe    : reel   : tableau (2*n1*n2) des coordonnees des points
c                         de la grille
c        we    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:39:33 1991
c Modified:     Tue Dec  3 10:46:32 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1d1d(n,x,nord,m,c,x0,x1,n1,ze,xe,we,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension c(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)
      dimension x01(1)
      dimension x11(1)

c Generation de la grille
      x01(1)=x0
      x11(1)=x1
      call splg1d(nd,x01,x11,n1,xe)

c Evaluation de la spline
      call spl1d(n,x,nord,m,c,n1,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1e.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d'une spline mono-dimensionnelle
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (n) des coordonnees des points
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution : nord
c        c     : reel   : tableau (n+m) des coefficients
c        ne    : entier : nombre de points a evaluer
c        xe    : reel   : tableau (ne) des coordonnees des points
c
c  SORTIE :
c
c        ze    : reel   : tableau (ne) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        we    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:41:03 1991
c Modified:     Tue Dec  3 10:46:54 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1e(n,x,nord,m,c,ne,xe,ze,we,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

      data G/1./

c     Evaluation de la fonction
      do 10 ine=1,ne
         call spl0e(nd,nord,m,n,x,G,c,1,xe(1,ine),ze(ine),we,iW,W
     $        ,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1e1d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d'une spline mono-dimensionnelle sur une grille reguliere
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (n) des coordonnees des points
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution : nord
c        c     : reel   : tableau (n+m) des coefficients
c        x0    : reel   : abcisse de l'origine de la grille
c        x1    : reel   : abcisse de l'extremite de la grille
c        n1    : entier : nombre de points suivant le premier axe
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        xe    : reel   : tableau (2*n1*n2) des coordonnees des points
c                         de la grille
c        we    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:42:21 1991
c Modified:     Tue Dec  3 10:47:09 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1e1d(n,x,nord,m,c,x0,x1,n1,ze,xe,we,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension c(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)
      dimension x01(1)
      dimension x11(1)

c Generation de la grille
      x01(1)=x0
      x11(1)=x1
      call splg1d(nd,x01,x11,n1,xe)

c Evaluation de la spline
      call spl1e(n,x,nord,m,c,n1,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1i.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation
c
c  ENTREE :
c
c        n       : entier : nombre de points de mesure
c        x       : reel   : tableau (n) des coordonnees des points
c        nord    : entier : ordre de la spline
c        m       : entier : nombre de monomes de la solution : nord
c        p       : reel   : valeur du parametre de lissage
c        c       : reel   : tableau (n+m) des coefficients
c        ne      : entier : nombre de points a evaluer
c        xe      : reel   : tableau (ne) des coordonnees des points
c
c  SORTIE :
c
c        ze      : reel   : tableau (ne) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        we      : reel   : tableau (3*n+m)
c        iW      : entier : tableau (nd*m)
c        W       : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Thu Oct 10 17:03:55 1991
c Modified:     Wed Dec 18 15:39:24 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1i(n,x,nord,m,p,ne,xe,ze,we,iW,W)

      parameter (nd=1)
      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      common/splds/Ds(nmax)

      dimension x(nd,*)
      dimension G(nd)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

      data G/1./

c Appel de spl0i
      do 10 ine=1,ne
         call spl0i(nd,nord,p,m,n,x,G,Ds,1,xe(1,ine),ze(ine)
     $	,we,iW,W,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1i1d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation,
c  sur une grille reguliere, et pour une spline 1D
c
c  ENTREE :
c
c        n       : entier : nombre de points de mesure
c        x       : reel   : tableau (n) des coordonnees des points
c        nord    : entier : ordre de la spline
c        m       : entier : nombre de monomes de la solution : nord
c        p       : reel   : valeur du parametre de lissage
c        x0      : reel   : abcisse de l'origine de la grille
c        x1      : reel   : abcisse de l'extremite de la grille
c        n1      : entier : nombre de points suivant le premier axe
c
c  SORTIE :
c
c        ze      : reel   : tableau (n1) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        xe      : reel   : tableau (2*n1*n2) des coordonnees des points
c                           de la grille
c        we      : reel   : tableau (3*n+m)
c        iW      : entier : tableau (nd*m)
c        W       : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Thu Oct 10 17:02:31 1991
c Modified:     Wed Dec 18 15:39:16 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1i1d(n,x,nord,m,p,x0,x1,n1,ze,xe,we,iW,W)

      parameter (nd=1)
      
      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)
      dimension x01(1)
      dimension x11(1)

c Generation de la grille
      x01(1)=x0
      x11(1)=x1
      call splg1d(nd,x01,x11,n1,xe)

c Evaluation de la spline
      call spl1i(n,x,nord,m,p,n1,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1ids.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation
c
c  ENTREE :
c
c        n       : entier : nombre de points de mesure
c        x       : reel   : tableau (n) des coordonnees des points
c        Ds      : reel   : tableau (n) des ponderations des mesures :
c                           s2(i) = Ds(i)**2 * s2
c        nord    : entier : ordre de la spline
c        m       : entier : nombre de monomes de la solution : nord
c        p       : reel   : valeur du parametre de lissage
c        c       : reel   : tableau (n+m) des coefficients
c        ne      : entier : nombre de points a evaluer
c        xe      : reel   : tableau (ne) des coordonnees des points
c
c  SORTIE :
c
c        ze      : reel   : tableau (ne) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        we      : reel   : tableau (3*n+m)
c        iW      : entier : tableau (nd*m)
c        W       : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Thu Oct 10 17:03:55 1991
c Modified:     Fri Dec 20 11:24:38 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1ids(n,x,Ds,nord,m,p,ne,xe,ze,we,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension Ds(*)
      dimension G(nd)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

      data G/1./

c Appel de spl0i
      do 10 ine=1,ne
         call spl0i(nd,nord,p,m,n,x,G,Ds,1,xe(1,ine),ze(ine)
     $	,we,iW,W,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1rs1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la fonction de Reinsch, pour un ensemble de points,
c  et pour une spline mono-dimensionnelle.
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     p0     :  reel    : valeur minimale du parametre de lissage
c     p1     :  reel    : valeur maximale du parametre de lissage
c     n1     :  reel    : nombre de points d'evaluation de la fonction
c
c  SORTIE :
c
c     Rs     :  reel    : tableau(n1) contenant les evaluations de la fonction
c
c  ZONE DE TRAVAIL :
c
c     xp     :  reel    : tableau(n1) contenant, en sortie, les valeurs de p,
c                         pour lesquelles la fonction a ete calculee.
c     iW     :  entier  : tableau(2*m)
c     W      :  reel    : tableau(7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:46:34 1991
c Modified:     Wed Dec  4 15:57:48 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1Rs1(n,nord,m,p0,p1,n1,Rs,xp,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension Rs(*)
      dimension xp(*)
      dimension iW(*)
      dimension W(*)

c Appel de spl0Rs1
      call spl0Rs1(nd,nord,m,n,p0,p1,n1,Rs,xp,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl1vm1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la fonction de Wahba, pour un ensemble de points,
c  et pour une spline mono-dimensionnelle.
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     p0     :  reel    : valeur minimale du parametre de lissage
c     p1     :  reel    : valeur maximale du parametre de lissage
c     n1     :  reel    : nombre de points d'evaluation de la fonction
c
c  SORTIE :
c
c     Vm     :  reel    : tableau(n1) contenant les evaluations de la fonction
c
c  ZONE DE TRAVAIL :
c
c     xp     :  reel    : tableau(n1) contenant, en sortie, les valeurs de p,
c                         pour lesquelles la fonction a ete calculee.
c     iW     :  entier  : tableau(2*m)
c     W      :  reel    : tableau(7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:45:14 1991
c Modified:     Tue Dec  3 10:49:16 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl1Vm1(n,nord,m,p0,p1,n1,Vm,xp,iW,W)

      parameter (nd=1)

      implicit real*8 (a-h,o-z)

      dimension Vm(*)
      dimension xp(*)
      dimension iW(*)
      dimension W(*)

c Appel de spl0Vm1
      call spl0Vm1(nd,nord,m,n,p0,p1,n1,Vm,xp,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2c.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des coefficients d'une spline bi-dimensionnelle .
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (2,n) des coordonnees des points
c     z      :  reel    : tableau (n) des mesures
c     G      :  reel    : tableau (2,2) des coefficients d'echelles
c
c     lissage:  entier  : parametre controlant le lissage des mesures :
c
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante
c                             du parametre de lissage est rendue dans P.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P. La valeur correspondante de la
c                             variance de mesure est rendue dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c     lordre :  entier  : 0 : pas de recherche de l'ordre optimal
c                         1 : recherche de l'ordre optimal rendu dans nord
c
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c     iopt   :  entier  : 0 : premier calcul de la spline
c                         1 : deuxieme calcul de la spline pour un meme
c                             ensemble de points mais des mesures differentes
c
c  SORTIE :
c
c     c      :  reel    : tableau(n+m)
c                         des coefficients de la spline
c
c     irep   :  entier  : compte-rendu :
c                          0 : OK
c                         -1 : parametre incorrect ou points mal disposes
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*m)
c     W      :  reel    : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:49:04 1991
c Modified:     Fri Nov 15 16:49:10 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2c(n,x,G,z,lissage,s2,p,lordre,nord,m,iopt,c,irep
     $     ,iW,W)

      parameter (nd=2)
      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      common/splds/Ds(nmax)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension z(*)
      dimension c(*)
      dimension W(*)
      dimension iW(*)

      external splT,splK

c Test sur le nb de points
      if(n.gt.nmax)then
         print 1000,nmax
         return
      endif

c Constitution de la matrice de ponderations Ds
      do 10 in=1,n
         Ds(in)=1.
10    continue

c Appel de sp0cvQ
      call sp0cvq(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $ ,c,irep,iW,W,splT,splK)

      return

 1000 format(' *** spl2c *** : nombre de points >',i5)

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2cds.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des coefficients d'une spline bi-dimensionnelle .
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (2,n) des coordonnees des points
c     G      :  reel    : tableau (2,2) des coefficients d'echelles
c     z      :  reel    : tableau (n) des mesures
c     Ds     :  reel    : tableau (n) des ponderations des erreurs de mesure :
c                         s2(i) = Ds(i)**2 * s2
c
c     lissage:  entier  : parametre controlant le lissage des mesures :
c
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante 
c                             du parametre de lissage est rendue dans P.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P. La valeur correspondante de la
c                             variance de mesure est rendue dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c     lordre :  entier  : 0 : pas de recherche de l'ordre optimal
c                         1 : recherche de l'ordre optimal rendu dans nord
c
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c     iopt   :  entier  : 0 : premier calcul de la spline
c                         1 : deuxieme calcul de la spline pour un meme
c                             ensemble de points mais des mesures differentes
c
c  SORTIE :
c
c     c      :  reel    : tableau(n+m)
c                         des coefficients de la spline
c
c     irep   :  entier  : compte-rendu :
c                          0 : OK
c                         -1 : parametre incorrect ou points mal disposes
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c  ZONES DE TRAVAIL :
c
c     iW     :  entier  : tableau (nd*m)
c     W      :  reel    : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Sep 27 15:23:13 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2cds(n,x,G,z,Ds,lissage,s2,p,lordre,nord,m,iopt,c
     $     ,irep,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension z(*)
      dimension Ds(*)
      dimension c(*)
      dimension W(*)
      dimension iW(*)

      external splT,splK

c Appel de sp0cvQ
      call sp0cvq(nd,nord,m,n,x,G,z,Ds,s2,p,lissage,lordre,iopt
     $ ,c,irep,iW,W,splT,splK)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la derivee d'une spline bi-dimensionnelle
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (2,n) des coordonnees des points
c        G     : reel   : tbleau (2,n) des coefficients d'echelles
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c        c     : reel   : tableau (n+m) des coefficients
c        idx   : entier : indice de la coordonnee suivant laquelle on derive
c        ne    : entier : nombre de points a evaluer
c        xe    : reel   : tableau (2,ne) des coordonnees des points
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations de la derivee
c
c  ZONE DE TRAVAIL :
c
c        We    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:50:58 1991
c Modified:     Tue Dec  3 10:52:58 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2d(n,x,G,nord,m,c,idx,ne,xe,ze,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splTdx,splKdx

c     Evaluation de la derivee
      do 10 ine=1,ne
         call spl0d(nd,nord,m,n,x,G,c,idx,1,xe(1,ine),ze(ine)
     $   ,we,iW,W,splTdx,splKdx)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2d2d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la derivee d'une spline bi-dimensionnelle,
c  sur une grille reguliere
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (2,n) des coordonnees des points
c        G     : entier : tableau (2,2) des coefficients d'echelle
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution :
c                           nord*(nord+1)/2
c        c     : reel   : tableau (n+m) des coefficients
c        idx   : entier : indice de la coordonnee suivant laquelle on derive
c        x0    : reel   : tableau (2) des coordonnees de l'origine
c                         de la grille
c        x1    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le premier axe
c        x2    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le deuxieme axe
c        n1    : entier : nombre de points suivant le premier axe
c        n2    : entier : nombre de points suivant le deuxieme axe
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations de la derivee
c
c  ZONE DE TRAVAIL :
c
c        xe    : reel   : tableau (2*n1*n2) des coordonnees des points
c                         de la grille
c        we    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:20:25 1991
c Modified:     Tue Dec  3 10:53:18 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2d2d(n,x,G,nord,m,c,idx,x0,x1,x2,n1,n2,ze,xe,we
     $     ,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension G(nd,nd)
      dimension c(*)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

c Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

c Evaluation de la spline
      ne=n1*n2
      call spl2d(n,x,G,nord,m,c,idx,ne,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2e.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d'une spline bi-dimensionnelle
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (2,n) des coordonnees des points
c        G     : reel   : tableau (2,2) des coefficients d'echelles
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c        c     : reel   : tableau (n+m) des coefficients
c        ne    : entier : nombre de points a evaluer
c        xe    : reel   : tableau (2,ne) des coordonnees des points
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        we    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:21:53 1991
c Modified:     Tue Dec  3 10:51:24 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2e(n,x,G,nord,m,c,ne,xe,ze,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

c     Evaluation de la fonction
      do 10 ine=1,ne
         call spl0e(nd,nord,m,n,x,G,c,1,xe(1,ine),ze(ine),we,iW,W
     $   ,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2e2d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d'une spline bi-dimensionnelle sur une grille reguliere
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (2,n) des coordonnees des points
c        G     : entier : tableau (2,2) des coefficients d'echelles
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution : 
c                         nord*(nord+1)/2
c        c     : reel   : tableau (n+m) des coefficients
c        x0    : reel   : tableau (2) des coordonnees de l'origine
c                         de la grille
c        x1    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le premier axe
c        x2    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le deuxieme axe
c        n1    : entier : nombre de points suivant le premier axe
c        n2    : entier : nombre de points suivant le deuxieme axe
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        xe    : reel   : tableau (2*n1*n2) des coordonnees des points
c                         de la grille
c        we    : reel   : tableau (n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:52:20 1991
c Modified:     Tue Dec  3 10:52:08 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2e2d(n,x,G,nord,m,c,x0,x1,x2,n1,n2,ze,xe,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension G(nd,nd)
      dimension c(*)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

c Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

c Evaluation de la spline
      ne=n1*n2
      call spl2e(n,x,G,nord,m,c,ne,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2i.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation
c
c  ENTREE :
c
c        n       : entier : nombre de points de mesure
c        x       : reel   : tableau (2,n) des coordonnees des points
c        G       : reel   : tableau (2,2) des oefficients d'echelle
c        nord    : entier : ordre de la spline
c        m       : entier : nombre de monomes de la solution :
c                           nord*(nord+1)/2
c        p       : reel   : valeur du parametre de lissage
c        c       : reel   : tableau (n+m) des coefficients
c        ne      : entier : nombre de points a evaluer
c        xe      : reel   : tableau (2,ne) des coordonnees des points
c
c  SORTIE :
c
c        ze      : reel   : tableau (ne) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        we      : reel   : tableau (3*n+m)
c        iW      : entier : tableau (nd*m)
c        W       : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:23:11 1991
c Modified:     Wed Dec 18 16:23:04 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2i(n,x,G,nord,m,p,ne,xe,ze,we,iW,W)

      parameter (nd=2)
      parameter (nmax=2000)

      implicit real*8 (a-h,o-z)

      common/splds/Ds(nmax)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

c Appel de spl0i
      do 10 ine=1,ne
         call spl0i(nd,nord,p,m,n,x,G,Ds,1,xe(1,ine),ze(ine),we,iW,W
     $   ,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2i2d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation,
c  sur une grille reguliere, et pour une spline 2D
c
c  ENTREE :
c
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (2,n) des coordonnees des points
c        G     : reel   : tableau (2,2) des coefficients d'echelles
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes de la solution :
c                         nord*(nord+1)/2
c        p     : reel   : valeur du parametre de lissage
c        x0    : reel   : tableau (2) des coordonnees de l'origine
c                         de la grille
c        x1    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le premier axe
c        x2    : reel   : tableau (2) des coordonnees de l'extremite
c                         de la grille suivant le deuxieme axe
c        n1    : entier : nombre de points suivant le premier axe
c        n2    : entier : nombre de points suivant le deuxieme axe
c
c  SORTIE :
c
c        ze    : reel   : tableau (n1*n2) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        xe    : reel   : tableau (2*n1*n2) des coordonnees des points
c                         de la grille
c        we    : reel   : tableau (3*n+m)
c        iW    : entier : tableau (nd*m)
c        W     : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:24:29 1991
c Modified:     Wed Dec 18 17:52:56 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2i2d(n,x,G,nord,m,p,x0,x1,x2,n1,n2,ze,xe
     $     ,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(*)
      dimension G(nd,nd)
      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension ze(*)
      dimension xe(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

c Generation de la grille
      call splg2d(nd,x0,x1,x2,n1,n2,xe)

c Evaluation de la spline
      ne=n1*n2
      call spl2i(n,x,G,nord,m,p,ne,xe,ze,we,iW,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2ids.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de l'indicateur d'erreur d'estimation
c
c  ENTREE :
c
c        n       : entier : nombre de points de mesure
c        x       : reel   : tableau (2,n) des coordonnees des points
c        G       : reel   : tableau (2,2) des oefficients d'echelle
c        Ds      : reel   : tableau (n) des ponderations des mesures :
c                           s2(i) = Ds(i)**2 * s2
c        nord    : entier : ordre de la spline
c        m       : entier : nombre de monomes de la solution :
c                           nord*(nord+1)/2
c        p       : reel   : valeur du parametre de lissage
c        c       : reel   : tableau (n+m) des coefficients
c        ne      : entier : nombre de points a evaluer
c        xe      : reel   : tableau (2,ne) des coordonnees des points
c
c  SORTIE :
c
c        ze      : reel   : tableau (ne) des evaluations
c
c  ZONE DE TRAVAIL :
c
c        we      : reel   : tableau (3*n+m)
c        iW      : entier : tableau (nd*m)
c        W       : reel   : tableau (7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:23:11 1991
c Modified:     Fri Dec 20 11:26:42 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2ids(n,x,G,Ds,nord,m,p,ne,xe,ze,we,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension G(nd,nd)
      dimension Ds(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)
      dimension iW(*)
      dimension W(*)

      external splT,splK

c Appel de spl0i
      do 10 ine=1,ne
         call spl0i(nd,nord,p,m,n,x,G,Ds,1,xe(1,ine),ze(ine),we,iW,W
     $   ,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2rs1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la fonction de Reinsch, pour un ensemble de points,
c  et pour une spline bi-dimensionnelle.
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     p0     :  reel    : valeur minimale du parametre de lissage
c     p1     :  reel    : valeur maximale du parametre de lissage
c     n1     :  reel    : nombre de points d'evaluation de la fonction
c
c  SORTIE :
c
c     Rs     :  reel    : tableau(n1) contenant les evaluations de la fonction
c
c  ZONE DE TRAVAIL :
c
c     xp     :  reel    : tableau(n1) contenant, en sortie, les valeurs de p,
c                         pour lesquelles la fonction a ete calculee.
c     iW     :  entier  : tableau(2*m)
c     W      :  reel    : tableau(7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 09:26:48 1991
c Modified:     Tue Dec  3 10:55:34 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2Rs1(n,nord,m,p0,p1,n1,Rs,xp,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension Rs(*)
      dimension xp(*)
      dimension iW(*)
      dimension W(*)

c Appel de spl0Rs1
      call spl0Rs1(nd,nord,m,n,p0,p1,n1,Rs,xp,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spl2vm1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation de la fonction de Wahba, pour un ensemble de points,
c  et pour une spline bi-dimensionnelle.
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     p0     :  reel    : valeur minimale du parametre de lissage
c     p1     :  reel    : valeur maximale du parametre de lissage
c     n1     :  reel    : nombre de points d'evaluation de la fonction
c
c  SORTIE :
c
c     Vm     :  reel    : tableau(n1) contenant les evaluations de la fonction
c
c  ZONE DE TRAVAIL :
c
c     xp     :  reel    : tableau(n1) contenant, en sortie, les valeurs de p,
c                         pour lesquelles la fonction a ete calculee.
c     iW     :  entier  : tableau(2*m)
c     W      :  reel    : tableau(7*n**2)
c
c Author:       Gerald Desroziers
c Created:      Mon Nov 18 10:08:47 1991
c Modified:     Tue Dec  3 10:55:44 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spl2Vm1(n,nord,m,p0,p1,n1,Vm,xp,iW,W)

      parameter (nd=2)

      implicit real*8 (a-h,o-z)

      dimension Vm(*)
      dimension xp(*)
      dimension iW(*)
      dimension W(*)

c Appel de spl0Rs1
      call spl0Vm1(nd,nord,m,n,p0,p1,n1,Vm,xp,W)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splb2c.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c
c Description:  
c
c  Calcul des coefficients d une spline par sous-domaines.
c  Le nombre maximal de partitions dans chacune des directions est
c  fixe a 8 (64 sous-domaines possibles).
c  Le nombre maximal de points par sous-domaine est fixe a 2000.
c
c  ENTREE :
c
c     n       : entier : nombre de mesures
c     x       : reel   : tableau (nd,n) des coordonnees des points
c     G       : reel   : tableau (nd,nd) des coefficients d echelles
c     z       : reel   : tableau (n) des mesures
c     lissage : entier : parametre controlant le lissage des mesures
c     s2      : reel   : variance de l erreur de mesure
c     p       : reel   : valeur du parametre de lissage
c     nord    : entier : ordre de la spline
c     m       : entier : nombre de monomes de la solution
c     nsdi    : entier : nombre de partitions en x
c     nsdj    : entier : nombre de partitions en y
c     inter   : entier : rapport nb de pts dans 1 sd / nb de pts dans
c                        une intersection
c     xd      : reel   : tableau (nd,nd) des coordonnees des points
c                        delimitant le domaine d analyse
c
c  SORTIE :
c
c     c       : reel   : tableau (nmax+mmax,nsdi*nsdj)des coefficients
c                        de la spline, avec nmax=2000
c                        et mmax=nordmax*(nordmax+1)/2 avec nordmax=2
c     irep    : entier : compte-rendu
c                         0 : OK
c                        -1 : points mal disposes (valeurs propres < 0)
c                        -2 : pas de solution pour p avec la
c                             methode de Reinsch
c                        -3 : pas de solution pour p avec la
c                             methode de Cross-Validation
c                        -4 : nombre de points > nmax dans un sous-domaine
c                        -5 : nombre de points = 0 dans un sous-domaine.
c
c  ZONES DE TRAVAIL :
c
c      iW     : entier : tableau (nd,m)
c      W      : reel   : tableau (5*nmax**2)
c                           
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:31:14 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splb2c(n,x,G,z,lissage,s2,p,nord,m,iopt,nsdi,nsdj,
     $ inter,xd,c,irep,iW,W)

      parameter (nd=2)
      parameter (nsdmax=20)
      parameter (nmax=2000)
      parameter (nordmax=2)   
      parameter (mmax=nordmax*(nordmax+1)/2)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/spl2bl/ai(nd,2,nsdmax),ns(nsdmax,nsdmax),
     $              xs(nd,nmax,nsdmax,nsdmax),zs(nmax,nsdmax,nsdmax)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(nmax)
      dimension nsd(nd)
      dimension xd(nd,nd)
      dimension c(nmax+mmax,nsdi,nsdj)
      dimension iW(nd,m)
      dimension W(5*nmax*nmax)

      dimension ci(nd,2)

      external splT
      external splK

c Initialisation de Ds
      do 10 in=1,nmax
         Ds(in)=1.
10    continue

c Generation des sous-domaines
      nsd(1)=nsdi
      nsd(2)=nsdj
      call splbsd(nd,nsd,inter,xd,ai)

      lordre=0

c Calcul des splines par sous-domaines
      do 100 insd=1,nsdi
      do 100 jnsd=1,nsdj
         ci(1,1)=ai(1,1,insd)
         ci(1,2)=ai(1,2,insd)
         ci(2,1)=ai(2,1,jnsd)
         ci(2,2)=ai(2,2,jnsd)
c       Selection des points
         call splbsel(nd,n,x,z,ci(:,1),ci(:,2),nmax,ns(insd,jnsd),
     $   xs(:,:,insd,jnsd),zs(:,insd,jnsd),irep)

      if(imprim.ge.1) then
         write(6,1000)insd,jnsd
         write(6,1001)ai(1,1,insd),ai(1,2,insd),ai(2,1,jnsd)
     $   ,ai(2,2,jnsd)
         write(6,1002)ns(insd,jnsd)
      end if

         if(irep.ne.0)then
            write(6,2000)
            irep=-4
            CALL ABOR1_SFX('SPLINES: ABORT')
         else if(ns(insd,jnsd).le.m)then
            write(6,3000)
         endif

c       Calcul de la spline
         if(ns(insd,jnsd).gt.m)then
           nn = ns(insd,jnsd)
           call sp0cvq(nd,nord,m,nn,xs(:,1:nn,insd,jnsd)
     $     ,G,zs(1:nn,insd,jnsd),Ds,s2,p,lissage,lordre,iopt
     $     ,c(1:nn+m,insd,jnsd),irep,iW,W(1:7*nn**2),splT,splK)
         endif
100   continue

1000  format(' *** splb2c *** :',/,'sd : i = ',i5,' j = ',i5)              
1001  format(' limites: x :',2f11.1,' y :',2f11.1)
1002  format(' nombre de points :',i5)
2000  format(' *** splb2c *** : nombre de points trop grand')
3000  format(' *** splb2c *** : nb de pts <= m : coef non calcules')

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splb2e.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d une spline 2d par blocs.
c
c  ENTREE :
c
c     nord   : entier : ordre de la spline
c     m      : entier : nombre de monomes
c     G      : reel   : tableau (nd,nd) des cefficients d echelles
c     nsdi   : entier : nombre de partitions en x
c     nsdj   : entier : nombre de partitions en y
c     c      : reel   : tableau (nmax+mmax), avec nmax=2000
c                       et mmax=nordmax*(nordmax+1)/2 avec nordmax=2
c     ne     : entier : nombre de points a evaluer
c     xe     : reel   : tableau (2,ne) des cordonnees des points
c
c  SORTIE :
c
c     ze     : reel   : tableau (ne) des evaluations
c
c  ZONES DE TRAVAIL :
c
c     we     : reel   : tableau (nmax+3*mmax)
c     iW     : entier : tableau (nd*mmax)
c     W      : reel   : tableau (5*nmax**2)
c
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:33:59 1991
c Modified:     Tue Sep 17 09:36:08 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splb2e(nord,m,G,nsdi,nsdj,c,ne,xe,ze,we,iW,W)

      parameter (nd=2)
      parameter (nsdmax=20)
      parameter (nmax=2000)
      parameter (nordmax=2)  
      parameter (mmax=nordmax*(nordmax+1)/2)

      implicit real*8 (a-h,o-z)

      common/spl2bl/ai(nd,2,nsdmax),ns(nsdmax,nsdmax),
     $              xs(nd,nmax,nsdmax,nsdmax),zs(nmax,nsdmax,nsdmax)

      dimension G(nd,nd)
      dimension nsd(nd)
      dimension c(nmax+mmax,nsdi,nsdj)
      dimension xe(nd,ne)
      dimension ze(ne)
      dimension we(nmax+3*mmax)
      dimension iW(nd,m)
      dimension W(5*nmax*nmax)

      external splT,splK

      nsd(1)=nsdi
      nsd(2)=nsdj

      do 10 ine=1,ne
         id=1
         call splbfin(nd,xe(:,ine),nsd,ai,id,idx,idx1)
         id=2
         call splbfin(nd,xe(:,ine),nsd,ai,id,idy,idy1)
         call splb2e1(nord,m,G,nsdi,nsdj,c
     $   ,xe(:,ine),idx,idx1,idy,idy1,ze(ine),iW,we,splT,splK)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splb2e1.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:36:20 1991
c Modified:     Tue Sep 17 09:36:53 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splb2e1(nord,m,G,nsdi,nsdj,c,xe
     $ ,idx,idx1,idy,idy1,ze,iW,we,splT,splK)

      parameter (nd=2)
      parameter (nmax=2000)
      parameter (nordmax=2)
      parameter (mmax=nordmax*(nordmax+1)/2)
      parameter (nsdmax=20)

      implicit real*8 (a-h,o-z)

      common/spl2bl/ai(nd,2,nsdmax),n(nsdmax,nsdmax),
     $              x(nd,nmax,nsdmax,nsdmax),z(nmax,nsdmax,nsdmax)

      dimension G(nd,nd)
      dimension c(nmax+mmax,nsdi,nsdj)
      dimension xe(nd)
      dimension iW(nd,m)
      dimension we(nmax+3*mmax)

      external splT,splK

      ne=1

c Calcul de la spline pour le sd idx*idy
      if(idx1.eq.0.and.idy1.eq.0)then
         if(n(idx,idy).ge.m)then
            nn=n(idx,idy)
            call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $      c(1:nn+m,idx,idy),ne,xe,ze,iW,we,splT,splK)
         endif
         return

c Calcul de la spline pour le sd idx*idx1
      else if(idx1.ne.0.and.idy1.eq.0)then
         if(n(idx,idy).ge.m.or.n(idx1,idy).ge.m)then
            r=(xe(1)-ai(1,1,idx1))/(ai(1,2,idx)-ai(1,1,idx1))
            alpha=(r-1.)*(r-1.)*(2*r+1.)
            ax=0.
            ax1=0.
            sum_a=0.
            if(n(idx,idy).ge.m)then
               ax=alpha
               sum_a=sum_a+ax
               nn=n(idx,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $         c(1:nn+m,idx,idy),ne,xe,zxy,iW,we,splT,splK)
            endif
            if(n(idx1,idy).ge.m)then
               ax1=1.-alpha
               sum_a=sum_a+ax1
               nn=n(idx1,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx1,idy),G,
     $         c(1:nn+m,idx1,idy),ne,xe,zx1y,iW,we,splT,splK)
            endif
            ax=ax  /sum_a
            ax1=ax1/sum_a
            ze=ax*zxy+ax1*zx1y
         endif
         return

c Calcul de la spline pour le sd idx*idy1
      else if(idx1.eq.0.and.idy1.ne.0)then
         if(n(idx,idy).ge.m.or.n(idx,idy1).ge.m)then
            r=(xe(2)-ai(2,1,idy1))/(ai(2,2,idy)-ai(2,1,idy1))
            alpha=(r-1.)*(r-1.)*(2*r+1.)
            ay=0.
            ay1=0.
            sum_a=0.
            if(n(idx,idy).ge.m)then
               ay=alpha
               sum_a=sum_a+ay
               nn=n(idx,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $         c(1:nn+m,idx,idy),ne,xe,zxy,iW,we,splT,splK)
            endif
            if(n(idx,idy1).ge.m)then
               ay1=1.-alpha
               sum_a=sum_a+ay1
               nn=n(idx,idy1)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy1),G,
     $         c(1:nn+m,idx,idy1),ne,xe,zxy1,iW,we,splT,splK)
            endif
            ay=ay  /sum_a
            ay1=ay1/sum_a
            ze=ay*zxy+ay1*zxy1
         endif
         return

c Calcul de la spline idx*idy, idx1*idy, idx*idy1, idx1*idy1
      else if(idx1.ne.0.and.idy1.ne.0)then
         if(n(idx,idy).ge.m.or.n(idx1,idy1).ge.m
     $   .or.n(idx,idy1).ge.m.or.n(idx1,idy1).ge.m)then
            rx=(xe(1)-ai(1,1,idx1))/(ai(1,2,idx)-ai(1,1,idx1))
            alphax=(rx-1.)*(rx-1.)*(2*rx+1.)
            ry=(xe(2)-ai(2,1,idy1))/(ai(2,2,idy)-ai(2,1,idy1))
            alphay=(ry-1.)*(ry-1.)*(2*ry+1.)
            axy=0.
            ax1y=0.
            axy1=0.
            ax1y1=0.
            sum_a=0.
            if(n(idx,idy).ge.m)then
               axy=alphax*alphay
               sum_a=sum_a+axy
               nn=n(idx,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy),G,
     $         c(1:nn+m,idx,idy),ne,xe,zxy,iW,we,splT,splK)
            endif
            if(n(idx1,idy).ge.m)then
               ax1y=(1-alphax)*alphay
               sum_a=sum_a+ax1y
               nn=n(idx1,idy)
               call sple(nd,nord,m,nn,x(:,1:nn,idx1,idy),G,
     $         c(1:nn+m,idx1,idy),ne,xe,zx1y,iW,we,splT,splK)
            endif
            if(n(idx,idy1).ge.m)then
               axy1=alphax*(1-alphay)
               sum_a=sum_a+axy1
               nn=n(idx,idy1)
               call sple(nd,nord,m,nn,x(:,1:nn,idx,idy1),G,
     S         c(1:nn+m,idx,idy1),ne,xe,zxy1,iW,we,splT,splK)
            endif
            if(n(idx1,idy1).ge.m)then
               ax1y1=(1-alphax)*(1-alphay)
               sum_a=sum_a+ax1y1
               nn=n(idx1,idy1)
               call sple(nd,nord,m,nn,x(:,1:nn,idx1,idy1),G,
     $         c(1:nn+m,idx1,idy1),ne,xe,zx1y1,iW,we,splT,splK)
            endif
            axy=axy    /sum_a
            ax1y=ax1y  /sum_a
            axy1=axy1  /sum_a
            ax1y1=ax1y1/sum_a
            ze=axy*zxy+axy1*zxy1+ax1y*zx1y+ax1y1*zx1y1
         endif
         return
      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splbfin.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:37:03 1991
c Modified:     Tue Sep 17 09:37:17 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splbfin(nd,xe,nsd,ai,id,idx,idx1)

      parameter (nsdmax=20)
      implicit real*8 (a-h,o-z)

      dimension xe(nd)
      dimension nsd(nd)
      dimension ai(nd,nd,nsdmax)

      idx1=0
      do 10 insd=1,nsd(id)-1        
         if(xe(id).le.ai(id,2,insd))then
            idx=insd
            insd1=insd+1
            if(xe(id).gt.ai(id,1,insd1))idx1=insd1
            return 
         endif
10    continue
      idx=nsd(id)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splbsd.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:37:27 1991
c Modified:     Tue Sep 17 09:37:38 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splbsd(nd,nsd,inter,xd,ai)

      parameter (nsdmax=20)
      parameter (ndmax=4)

      implicit real*8 (a-h,o-z)

      dimension nsd(nd)
      dimension xd(nd,nd)
      dimension ai(nd,nd,nsdmax)
      dimension dxi(ndmax)
      dimension dxr(ndmax)

      do 01 id=1,nd
         dxi(id)=xd(2,id)-xd(1,id)
         dxi(id)=dxi(id)/nsd(id)
         dxr(id)=dxi(id)/(2*inter-2)
01    continue

      do 10 id=1,nd
         ai(id,1,1)=xd(1,id)
         do 05 insd=2,nsd(id)
            ai(id,1,insd)=xd(1,id)+(insd-1)*dxi(id)-dxr(id)
05       continue
         ai(id,2,nsd(id))=xd(2,id)
         do 06 insd=1,nsd(id)-1
            ai(id,2,insd)=xd(2,id)-(nsd(id)-insd)*dxi(id)+dxr(id)
06       continue
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splbsel.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Tue Sep 17 09:37:51 1991
c Modified:     Tue Sep 17 09:38:03 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splbsel(nd,n,x,z,ai,bi,nmax,ns,xs,zs,irep)

      parameter (nsdmax=20)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension z(n)
      dimension ai(nd)
      dimension bi(nd)
      dimension xs(nd,nmax)
      dimension zs(nmax)

      irep=0

      ns=0
      do 10 in=1,n
         do 05 id=1,nd
            if(x(id,in).lt.ai(id).or.x(id,in).gt.bi(id))goto 10
05       continue
         ns=ns+1
         if(ns.gt.nmax)then
            irep=-1
            return
         endif
         do 06 id=1,nd
            xs(id,ns)=x(id,in)
06       continue
         zs(ns)=z(in)
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splbvm.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c
c Description:  
c
c  calcul du coefficient de normalisation de la fonction de structure
c
c  ENTREE :
c
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     bi     :  reel    : valeurs propres de R'KR
c     wi     :  reel    : U'R'z
c     p      :  reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     bn     :  reel    : valeur du coefficient de normalisation
c
c Author:       Gerald Desroziers
c Created:      Thu Apr  4 16:25:17 1991
c Modified:     Thu Apr  4 16:33:52 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splbvm(m,n,bi,wi,p,bn)

      implicit real*8 (a-h,o-z)

      dimension bi(*),wi(*)

      bn=0.
      dn=0.
      do 05 inm=1,n-m
         bn=bn+(wi(inm)**2)/(bi(inm)+n*p)**2
         dn=dn+1./(bi(inm)+n*p)
05    continue
      bn=bn/dn

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splc.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  calcul des coefficients c et d
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     x      :  reel    : tableau (nd,n) des coordonnees des points
c     G      :  reel    : tableau (nd,nd) des coefficients de la
c                         distance entre 2 points
c     z      :  reel    : tableau (n) des mesures
c     Ds     :  reel    : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i)**2 * s2
c     p      :  reel    : valeur du parametre de lissage
c     Q      : reel     : tableau (n,n) = R*((R'KR+n*p*I)-1)*R'
c
c  SORTIE :
c
c     iE     : entier   : tableau (nd,m) des exposants des monomes
c     Tm     : reel     : tableau (n,m) = (Ds-1)*T
c     TT     : reel     : tableau (m,m) = (Tm'Tm)-1
c     TTT    : reel     : tableau (m,n) = (Tm'*Tm)-1 c Tm'
c     K      : reel     : tableau (n,n) des noyaux
c     Kc     : reel     : tableau (n) = (Ds-1)*(z-K*c)
c     c      : reel     : coefficients c et d
c
c  EXTERNAL :
c
c     splT   : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                           Calcul de la matrice Tm des monomes.
c     splK   : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                           Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 16:04:03 1991
c Modified:     Fri Dec 20 11:30:51 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splc(nd,nord,m,n,x,G,z,Ds,iE,TTT,rK,Q,RKc
     $     ,c,splT,splK)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimc/impc

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension z(n)
      dimension Ds(n)
      dimension iE(nd,m)
      dimension Q(n,n)
      dimension TTT(m,n)
      dimension rK(n,n)
      dimension rKc(n)
      dimension c(n+m)

      external splT,splK

c     Calcul de c
c     -----------

c     Calcul de c = Qz = R((R'KR+n*p*I)-1)R'z
      call mxmspl(Q,n,z,n,c,1)
      if(imprim.eq.1) print *,' *** splc *** : fin de mxmspl '

c     Calcul de d
c     -----------

      if(m.ne.0)then

c     Calcul de K*c
         call mxmspl(rK,n,c,n,rKc,1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxmspl '
         
c     Calcul de z - K*c
         call mxsub(z,rKc,rKc,n,1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxsub '
         
c     Calcul de (Ds-1) * (z-K*c)
         call mxidml(Ds,rKc,rKc,n,1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxidml '

c     Calcul de d = (Tm'*Tm)-1 * Tm' * (Ds-1) * (z-K*c)
         call mxmspl(TTT,m,rKc,n,c(n+1),1)
         if(imprim.eq.1) write(6,*) ' *** splc *** : fin de mxmspl '

      endif

      if(impc.eq.1)then
         call impmat(c,n+m,1,1,n+m,1,1,' c ')
      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spld.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  evaluation de la derivee d'une spline
c
c  ENTREE :
c
c        nd    : entier : dimension de l'espace
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (n) des coordonnees des points
c        G     : reel   : tableau (nd,nd) des coefficients de
c                         la distance entre 2 points
c        c     : reel   : tableau (n+nord) des coefficients
c        idx   : entier : indice de la coordonnee suivant laquelle on derive
c        ne    : entier : nombre de points a evaluer
c        xe    : reel   : tableau (ne) des coordonnees des points
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations
c
c  ZONES DE TRAVAIL :
c
c        iW    : entier : tableau (nd*m)
c        we    : reel   : tableau (ne*(n+m))
c
c  EXTERNAL :
c        splTdx: subroutine : de la forme splTdx(nd,m,n,x,iW,idx,T)
c                             Calcul de la derivee de Tm
c        splKdx: subroutine : de la forme splKdx(nd,nord,n,x,n,x,G,idx,K)
c                             Calcul de la derivee de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:41:45 1991
c Modified:     Fri Nov 15 15:44:05 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spld(nd,nord,m,n,x,G,c,idx,ne,xe,ze,iE,we
     $     ,splTdx,splKdx)

      implicit real*8 (a-h,o-z)

      dimension iE(nd,*)
      dimension x(nd,*)
      dimension G(nd,*)
      dimension c(*)
      dimension xe(nd,*)
      dimension ze(*)
      dimension we(*)

      external splTdx,splKdx

      m1=1
      m2=m1+n*ne

c Calcul de la matrice dKxe
      call splKdx(nd,nord,ne,xe,n,x,G,idx,we(m1))

c Calcul de dKxe.c
      call mxmspl(we(m1),ne,c,n,ze,1)

      if(m.ne.0)then

c Generation des exposants des monomes
      call spliE(nd,nord-1,m,iE)

c Calcul de la matrice dTxe
      call splTdx(nd,m,ne,xe,iE,idx,we(m2))

c Calcul dTxe.d
      call mxmspl(we(m2),ne,c(n+1),m,we(m1),1)

c Calcul de dTxe.d + dKxe.c
      call mxadd(we(m1),ze,ze,ne,1)

      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spld2v.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la derivee seconde du Vm
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     d2Vm  : reel    : valeur de la derivee seconde du Vm
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:44:24 1991
c Modified:     Fri Nov 15 15:45:30 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spld2V(m,n,b,w,p,d2Vm)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      s1=0.
      s2=0.
      s3=0.
      sb2=0.
      sb3=0.
      sb4=0.

      nm=n-m
      do 1 inm=1,nm
         a=1./(b(inm)+n*p)
         a2=a**2
         b2=w(inm)**2*a2
         s1=s1+a
         s2=s2+a2
         s3=s3+a2*a
         sb2=sb2+b2
         sb3=sb3+b2*a
         sb4=sb4+b2*a2
1     continue

      d2Vm=3.*s2**2*sb2-4.*s2*s1*sb3+3.*s1**2*sb4-2.*s3*s1*sb2
      d2Vm=d2Vm/(s1**4)
      d2Vm=d2Vm*2.*n**3

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spldrs.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la derivee de la fonction de reinsch
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     drs   : reel    : valeur de la derivee de la fonction de Reinsch
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:45:38 1991
c Modified:     Fri Nov 15 15:46:49 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spldrs(m,n,b,w,p,drs)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      drs=0.
      do 1 inm=1,nm
         d=b(inm)+n*p
         drs=drs + w(inm)**2 * b(inm)/(d**3)
1     continue
      drs=2.*n*p*drs

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splds2v.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
*  Calcul de la derivee du s2 de Wahba
*
*  ENTREE :
*
*     m     : entier  : nombre de monomes
*     n     : entier  : nombre de mesures
*     b     : reel    : tableau (n-m) des valeurs propres de R'KR
*     w     : reel    : tableau (n-m) = U'R'z
*     p     : reel    : valeur du parametre de lissage
*
*  SORTIE :
*
*     ds2v  : reel    : valeur de la derivee du s2 de Wahba
*
c Author:       Gerald Desroziers
c Created:      Tue Oct  8 15:55:27 1991
c Modified:     Tue Oct  8 16:26:48 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splds2v(m,n,b,w,p,ds2v)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      ds2a=0.
      ds2b=0.
      do 10 inm=1,nm
         di=b(inm)+n*p
         di=1./di
         di2=di**2
         di3=di**3
         wi2=w(inm)**2
         ds2a=ds2a + di
         do 05 jnm=1,nm
            dj=b(jnm)+n*p
            dj=1./dj
            dj2=dj**2
            ds2b=ds2b + wi2*(di2*dj +n*p*(-2*di3*dj + di2*dj2))
05       continue	
10    continue
	
      ds2v=(n/(ds2a**2))*ds2b

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spldv.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la derivee de Vm
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     dVm   : reel    : valeur de la derivee du Vm
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:47:08 1991
c Modified:     Fri Nov 15 15:48:10 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spldV(m,n,b,w,p,dVm)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      s1=0.
      s2=0.
      sb2=0.
      sb3=0.

      nm=n-m
      do 1 inm=1,nm
         a=1./(b(inm)+n*p)
         a2=a**2
         b2=w(inm)*w(inm)*a2
         s1=s1+a
         s2=s2+a2
         sb2=sb2+b2
         sb3=sb3+b2*a
1     continue
      dVm=s2*sb2-s1*sb3
      dVm=2.*n**2*dVm/(s1**3)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         sple.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Evaluation d'une spline
c
c  ENTREE :
c
c        nd    : entier : dimension de l'espace
c        nord  : entier : ordre de la spline
c        m     : entier : nombre de monomes
c        n     : entier : nombre de points de mesure
c        x     : reel   : tableau (n) des coordonnees des points
c        G     : reel   : tableau (nd,nd) des coefficients de
c                         la distance entre 2 points
c        c     : reel   : tableau (n+nord) des coefficients
c        ne    : entier : nombre de points a evaluer
c        xe    : reel   : tableau (ne) des coordonnees des points
c
c  SORTIE :
c
c        ze    : reel   : tableau (n) des evaluations
c
c  ZONES DE TRAVAIL :
c
c        iW    : entier : tableau (nd*m)
c        we    : reel   : tableau (ne*(n+m))
c
c  EXTERNAL :
c        splT  : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                             Calcul de la matrice des monomes.
c        splK  : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                             Calcul de la matrice K.
c
c Author:       Desroziers Gerald
c Created:      Wed Nov 20 14:40:22 1991
c Modified:     Wed Nov 20 15:42:24 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France GMME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine sple(nd,nord,m,n,x,G,c,ne,xe,ze,iE,we,splT,splK)

      parameter (nmax=2000)
      parameter (nordmax=2)
      parameter (mmax=nordmax*(nordmax+1)/2)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension c(n+m)
      dimension xe(nd)
      dimension iE(nd,m)
      dimension we(nmax+3*mmax)

      dimension zout(1)

      external splT,splK

      m1=1
      m2=m1+n*ne
      m3=m2+m*ne

c Calcul de la matrice Kxe
      call splK(nd,nord,ne,xe,n,x,G,we(m1:m2-1))

c Calcul de Kxe.c
      call mxmspl(we(m1:m2-1),ne,c(1:n),n,zout,1)

      if(m.ne.0)then

c Generation des exposants des monomes
      call spliE(nd,nord-1,m,iE)

c Calcul de la matrice Txe
      call splT(nd,m,ne,xe,iE,we(m2:m3-1))

c Calcul Txe.d
      call mxmspl(we(m2:m3-1),ne,c(n+1:n+m),m,we(m1),1)

c Calcul de Txe.d + Kxe.c
c modif VM
c     call mxadd(we(m1:m2-1),ze,ze,ne,1)
      ze = zout(1) + we(m1)

      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splg1d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Generation d'une grille reguliere
c
c  ENTREE :
c
c        nd    : entier : dimension de l'espace
c        x0    : reel   : abcisse de l'origine de la grille
c        x1    : reel   : abcisse de l'extremite de la grille
c        ne    : entier : nombre de points de la grille
c
c  SORTIE :
c
c        xe    : reel   : tableau (ne) des coordonnees des points
c                         de la grille
c
c Author:       Gerald Desroziers
c Created:      Fri Oct 11 13:58:59 1991
c Modified:     Fri Oct 11 14:39:49 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splg1d(nd,x0,x1,ne,xe)

      implicit real*8 (a-h,o-z)

      dimension x0(*)
      dimension x1(*)
      dimension xe(nd,*)
      dimension dx1(4)

* Generation de la grille

      do 10 id=1,nd
      if(ne.ne.1)then
         dx1(id)=(x1(id)-x0(id))/(ne-1)
      else
         dx1(id)=0.
      endif
10    continue

      do 100 ie=1,ne
      do 100 id=1,nd
         xe(id,ie)=x0(id)+(ie-1)*dx1(id)
100   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splg2d.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Generation d'une grille reguliere
c
c  ENTREE :
c
c        nd    : entier : dimension de l'espace
c        x0    : reel   : tableau (nd) des coordonnees de l'origine
c                         de la grille
c        x1    : reel   : tableau (nd) des coordonnees de l'extremite
c                         de la grille suivant le premier axe
c        x2    : reel   : tableau (nd) des coordonnees de l'extremite
c                         de la grille suivant le deuxieme axe
c        n1    : entier : nombre de points suivant le premier axe
c        n2    : entier : nombre de points suivant le deuxieme axe
c
c  SORTIE :
c
c        xe    : reel   : tableau (nd*n1*n2) des coordonnees des points
c                         de la grille
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:49:53 1991
c Modified:     Fri Nov 15 15:51:45 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splg2d(nd,x0,x1,x2,n1,n2,xe)

      implicit real*8 (a-h,o-z)

      dimension x0(*)
      dimension x1(*)
      dimension x2(*)
      dimension dx1(4)
      dimension dx2(4)
      dimension x01(4)
      dimension xe(nd,n1,n2)

c Generation de la grille

      do 10 id=1,nd
         if(n1.ne.1)then
            dx1(id)=(x1(id)-x0(id))/(n1-1)
         else
            dx1(id)=0.
         endif
         if(n2.ne.1)then
            dx2(id)=(x2(id)-x0(id))/(n2-1)
         else
            dx2(id)=0.
         endif
10    continue

      do 100 i1=1,n1
         do 50 id=1,nd
            x01(id)=x0(id)+(i1-1)*dx1(id)
50       continue
         do 70 i2=1,n2
            do 60 id=1,nd
               xe(id,i1,i2)=x01(id)+(i2-1)*dx2(id)
60          continue
70       continue
100   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spli.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de l'indicateur d'erreur d'estimation
c
c  ENTREE :
c
c     nd      :  entier  : dimension de l'espace
c     nord    :  entier  : ordre de la spline
c     p       :  reel    : valeur du parametre de lissage
c     m       :  entier  : nombre de monomes
c     n       :  entier  : nombre de mesures
c     x       :  reel    : tableau (nd,n) des coordonnees des points
c     Ds      :  reel    : tableau (n) des ponderations des mesures :
c                          s2(i) = Ds(i)**2 * s2
c     G       :  reel    : tableau (nd,nd) des coefficients de la
c                          distance entre 2 points
c     ne      :  entier  : nombre de points a evaluer
c     xe      :  reel    : tableau(nd,ne) des coordonnees des points
c     iE      :  entier  : tableau(nd,m) des exposants des monomes
c     TTT     :  reel    : (Tm'*Tm)-1 * Tm'
c     rK      :  reel    : K
c     Q       :  reel    : R*((R'KR+n*p*I)-1)*R'
c     QK      :  reel    : (I-QK)
c     rn      :  reel    : coefficient de normalisation
c
c  SORTIE :
c
c     ri      :  reel    : tableau (ne) contenant les valeurs de
c                          l'indicateur d'erreur d'estimation
c
c  ZONES DE TRAVAIL :
c
c     ck      :  reel    : tableau (n,ne) des coefficients ck
c     Kxe     :  reel    : tableau de dimension ne*n
c     wn      :  reel    : tableau de dimension ne*n
c     Txe     :  reel    : tableau (ne,m) des monomes
c
c  EXTERNAL :
c
c     splT    : subroutine : de la forme splT(nd,m,n,x,iW,T)
c                           Calcul de la matrice Tm des monomes.
c     splK    : subroutine : de la forme splK(nd,nord,n,x,n,x,G,K)
c                           Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Thu Oct 10 16:50:59 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spli(nd,nord,p,m,n,x,G,Ds,ne,xe,iE
     $     ,TTT,rK,Q,QK,rn,ri
     $     ,ck,rKxe,wn,Txe,splT,splK)

      implicit real*8 (a-h,o-z)

      common/splime/imprie
      common/splimck/impck

      dimension x(nd,*)
      dimension G(nd,*)
      dimension Ds(*)
      dimension xe(nd,*)
      dimension iE(nd,*)
      dimension TTT(m,*)
      dimension rK(n,*)
      dimension Q(n,*)
      dimension QK(n,*)
      dimension ri(*)
      dimension ck(n,*)
      dimension rKxe(n,*)
      dimension wn(*)
      dimension Txe(ne,*)

      external splT,splK

c Calcul de ck
c-------------

c Calcul de la matrice Txe
      call splT(nd,m,ne,xe,iE,Txe)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de splt '

c Calcul de la matrice Kxe'
      call splK(nd,nord,n,x,ne,xe,G,rKxe)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de splk '

c Calcul de T(T'T)-1 Txe'
      call mtxmt(TTT,n,Txe,m,wn,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mtxmt '

c Calcul de (Ds-1) T(T'T)-1 Txe'
      call mxidml(Ds,wn,wn,n,m)

c Calcul de (Id-QK)T(T'T)-1 Txe'
      call mxmspl(QK,n,wn,n,ck,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mxmspl '

c Calcul de QKxe'
      call mxmspl(Q,n,rKxe,n,wn,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mxmspl '

c Calcul de ck = QKxe' + (Id-QK)T(T'T)-1 Txe'
      call mxadd(wn,ck,ck,n,ne)
      if(imprie.eq.1) write(6,*)' *** spli *** : fin de mxadd '
      if(impck.eq.1)then
         call impmat(ck,n,ne,1,n,1,ne,' ck ')
      endif

c Calcul de l'ecart-type d'erreur d'estimation
c --------------------------------------------

      rnp=n*p
      zero=0.

      do 50 ine=1,ne
         ri(ine)=0.
         do 40 in=1,n
            ri(ine)=ri(ine) - 2*rKxe(in,ine)*ck(in,ine)
     $           + (ck(in,ine) * Ds(in) )**2 * rnp
            do 30 jn=1,n
               ri(ine)=ri(ine) + rK(in,jn)*ck(in,ine)*ck(jn,ine)
 30         continue
 40      continue
         ri(ine)=rn*ri(ine)
         if(ri(ine).lt.zero)then
            ri(ine)=0.
         else
            ri(ine)=sqrt(ri(ine))
         endif
 50   continue

      return
      end


!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splie.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Recherche des exposants des monomes
c
c  ENTREE :
c
c     nd     : entier : dimension de l'espace
c     ndeg   : entier : degre maximal des monomes
c
c  SORTIE :
c
c     iE     : entier : tableau (nd,m) des exposants des monomes
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:48:20 1991
c Modified:     Fri Nov 15 15:49:30 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spliE(nd,ndeg,m,iE)

      parameter (ndimma=4)

      dimension nmonv(ndimma)
      dimension iE(nd,m)

      do 10 id=1,nd
         nmonv(id)=1
         iE(id,1)=0
10    continue

      nmon=1
      nmon0=1

      do 500 id=1,ndeg
        do 100 iv=1,nd
          nmonc=0
          do 50 ip=nmonv(iv),nmon0
            nmon=nmon+1
            nmonc=nmonc+1
            do 40 im=1,nd
               if(im.eq.iv)then
                 iE(im,nmon)=iE(im,ip)+1
               else
                 iE(im,nmon)=iE(im,ip)
               endif
40          continue
50        continue
          nmonv(iv)=nmon-nmonc+1
100     continue
        nmon0=nmon
500   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splimi.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:
c
c Initialisation des impressions 
c  
c Author:       Desroziers Gerald
c Created:      Mon Dec  2 15:50:56 1991
c Modified:     Wed Jul  8 12:23:36 1992 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France GMME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      block data

      common/splimp/imprim
      common/splime/imprie

      common/splimc/impc
      common/splimck/impck
      common/splimt/imptt
      common/splimv/impvp
      common/splimr/impr
      common/splimk/impk
      common/splimu/impu
      common/splimd/impdb
      common/splirn/imprn
      common/splimq/impq
      common/splimw/impw
      common/splikd/impkd
      common/splikr/impkr
      common/splikv/impkv
      common/splikvd/impkvd
      common/splikvr/impkvr

c Impression du deroulement du programme,

c     dans les sp de calcul des coefficients,
      data imprim/0/
c     dans les sp d'evaluation.
      data imprie/0/

c Impression des matrices

c Calcul des coefficients
c------------------------

c splc
      data impc/0/

c splr
      data imptt/0/
      data impvp/0/
      data impr/0/

c splu
      data impk/0/
      data impu/0/
      data impdb/0/

c sp0vpq
      data imprn/0/

c splvpq
      data impq/0/

c splw
      data impw/0/

c Evaluations
c------------

c spli
      data impck/0/

c Spline vectorielle
c-------------------

      data impkd/0/
      data impkr/0/
      data impkv/0/
      data impkvd/0/
      data impkvr/0/

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splk.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la matrice K des noyaux
c
c  ENTREE :
c
c     nd    : entier  : dimension de l'espace
c     nord  : entier  : ordre de la spline
c     n     : entier  : nombre de mesures
c     x     : reel    : tableau (nd,n) des coordonnees des points
c     G     : reel    : tableau (nd,nd) des coefficients de
c                       la distance entre 2 points
c
c
c  SORTIE :
c
c     K     : reel    : tableau (n,n) des noyaux splines
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:52:15 1991
c Modified:     Fri Nov 15 15:54:10 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splK(nd,nord,n1,x1,n2,x2,G,RK)

      implicit real*8 (a-h,o-z)

      dimension x1(nd,n1)
      dimension x2(nd,n2)
      dimension G(nd,nd)
      dimension RK(n1,n2)

c Exposant du noyau
      exp=(2*nord-nd)/2.

      if(mod(nd,2).eq.0)then

c     Calcul de K dans le cas d'un espace de dimension paire

         isigne=(-1)**(1+nord+nd/2)
         do 110 i1=1,n1
            do 110 i2=1,n2
               d2=0.
               do 100 id=1,nd
               do 100 jd=1,nd
                  di=x1(id,i1)-x2(id,i2)
                  dj=x1(jd,i1)-x2(jd,i2)
                  d2=d2 + G(id,jd)*di*dj
100            continue
               if(d2.ne.0.)then
                  RK(i1,i2) = isigne * .5 * log(d2) * d2**exp
               else
                  RK(i1,i2)=0.
               endif
110      continue

      else

c     Calcul de K dans le cas d'un espace de dimension impaire

         isigne=(-1)**(nord+nd/2)
         do 210 i1=1,n1
            do 210 i2=1,n2
               d2=0.
               do 200 id=1,nd
               do 200 jd=1,nd
                  di=x1(id,i1)-x2(id,i2)
                  dj=x1(jd,i1)-x2(jd,i2)
                  d2=d2 + G(id,jd)*di*dj
200            continue
               if(d2.ne.0.)then
                  RK(i1,i2) = isigne * d2**exp
               else
                  RK(i1,i2)=0.
               endif
210      continue

      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splkdx.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la derivee de la matrice K par rapport a une coordonnee
c
c  ENTREE :
c
c     nd    : entier  : dimension de l'espace
c     nord  : entier  : ordre de la spline
c     n     : entier  : nombre de mesures
c     x     : reel    : tableau (nd,n) des coordonnees des points
c     G     : reel    : tableau (nd,nd) des coefficients de
c                       la distance entre 2 points
c     idx   : entier  : indice de la coordonnee suivant laquelle on derive
c
c
c  SORTIE :
c
c     K     : reel    : tableau (n,n) des noyaux splines
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:54:24 1991
c Modified:     Fri Nov 15 15:55:45 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splKdx(nd,nord,n1,x1,n2,x2,G,idx,RK)

      implicit real*8 (a-h,o-z)

      dimension x1(nd,*)
      dimension x2(nd,*)
      dimension G(nd,nd)
      dimension RK(n1,*)

c  Exposant du noyau
      exp=(2*nord-nd)/2.

      if(mod(nd,2).eq.0)then

c     Calcul de K dans le cas d'un espace de dimension paire

         isigne=(-1)**(1+nord+nd/2)
         do 110 i1=1,n1
            do 110 i2=1,n2
               d2=0.
               dd2=0.
               do 100 id=1,nd
               do 100 jd=1,nd
                  di=x1(id,i1)-x2(id,i2)
                  dj=x1(jd,i1)-x2(jd,i2)
                  d2=d2 + G(id,jd)*di*dj
                  if(id.eq.idx)then
                     dd2=dd2 + G(id,jd)*dj
                  endif
                  if(jd.eq.idx)then
                     dd2=dd2 + G(id,jd)*di
                  endif
100            continue
               if(d2.ne.0.)then
                  if(exp.gt.1.)then
                    RK(i1,i2) = isigne * .5
     $              * ( d2**(exp-1.) + log(d2) * exp*d2**(exp-1.) )*dd2
                  else
                    RK(i1,i2) = isigne * .5 * ( 1. + log(d2) )*dd2
                  endif
               else
                  RK(i1,i2)=0.
               endif
110      continue

      else

c     Calcul de K dans le cas d'un espace de dimension impaire

         isigne=(-1)**(nord+nd/2)
         do 210 i1=1,n1
            do 210 i2=1,n2
               d2=0.
               dd2=0.
               do 200 id=1,nd
               do 200 jd=1,nd
                  di=x1(id,i1)-x2(id,i2)
                  dj=x1(jd,i1)-x2(jd,i2)
                  d2=d2 + G(id,jd)*di*dj
                  if(id.eq.idx)then
                     dd2=dd2 + G(id,jd)*dj
                  endif
                  if(jd.eq.idx)then
                     dd2=dd2 + G(id,jd)*di
                  endif
200            continue
               if(d2.ne.0.)then
                  RK(i1,i2) = isigne * exp * (d2**(exp-1.)) * dd2
               else
                  RK(i1,i2)=0.
               endif
210      continue

      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splm.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du nombre de monomes de degre < nord-1
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre
c
c  SORTIE :
c
c     M      :  entier  : nombre de monomes
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:56:04 1991
c Modified:     Fri Nov 15 15:57:01 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splM(nd,nord,M)

      if(nd.eq.1)then
         M=nord
      else if(nd.eq.2)then
         M=nord*(nord+1)/2
      else if(nd.eq.3)then
         M=nord*(nord+1)*(nord+2)/6
      else if(nd.eq.4)then
         M=nord*(nord+1)*(nord+2)*(nord+3)/24
      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splp.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Determination du parametre de lissage p
c
c  ENTREE :
c
c     nd     :  entier  : dimension de l'espace
c     nord   :  entier  : ordre de la spline
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c
c     lissage:  entier  :
c                         0 : Pas de lissage
c                         1 : La variance d'erreur de mesure S2 est
c                             connue. La valeur correspondante
c                             du parametre de lissage est rendue dans P.
c                         2 : La variance d'erreur de mesure est inconnue.
c                             La methode de Validation Croisee rend la
c                             valeur "optimale" du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen aux stations est rendu
c                             dans S2.
c                         3 : On donne la valeur du parametre de lissage
c                             dans P.
c                             L'ajustement carre moyen des mesures est rendu
c                             dans S2.
c
c     b      : reel     : tableau (n-m) des valeurs propres de R'KR
c     w      : reel     : tableau (n-m) = U'R'z
c
c  ENTREE / SORTIE :
c
c     s2     :  reel    : variance de l'erreur de mesure
c     p      :  reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     irep   :  entier  : compte-rendu :
c
c                          0 : OK
c                         -2 : pas de solution pour P avec S2 connu
c                         -3 : pas de solution pour P avec la
c                              methode de Cross-Validation
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:17:27 1991
c Modified:     
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splp(nd,m,n,s2,p,lissage,b,w,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m

      if(lissage.eq.1)then
c        Recherche de la valeur de P pour S2 connu, par la methode de Wahba
         p0=0.
         call splps2v(m,n,b,w,s2,p0,p,irep)
         if(irep.ne.0)then
            irep=-2
            return
         endif

      else if(lissage.eq.10)then
c        Recherche de la valeur de P pour S2 connu, par la methode de Reinsch
         p0=0.
         call splpr(m,n,b,w,s2,p0,p,irep)
         if(irep.ne.0)then
            irep=-2
            return
         endif

      else if(lissage.eq.2)then
c        Recherche de la valeur de P par la methode de G.C.V
         p0=0.
         call splpv(m,n,b,w,p0,p,irep)
         if(irep.ne.0)then
            irep=-3
         endif

c        Calcul de la variance d'erreur de mesure correspondante
         call spls2v(m,n,b,w,p,s2)

      else if(lissage.eq.3)then
c        Calcul de l'ajustement correspondant a une valeur de P donnee
         call splrs(m,n,b,w,p,s2)

      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splpr.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du parametre de lissage optimal p au sens de Reinsch
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     s2    : reel    : variance de l'erreur de mesure
c     p0    : reel    : valeur de p d'ou l'on demarre l'algorithme
c
c  SORTIE :
c
c     p     : reel    : valeur du parametre de lissage
c
c     irep  : entier  : compte-rendu :
c
c                        0 : OK
c                       -3 : solution < 0
c                       -5 : nombre d'iterations maximal de la methode
c                            de Newton atteint (20)
c                       -6 : s2 > valeur limite de la fonction de Reinsch.
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 11:26:19 1991
c Modified:     Mon Mar  2 10:07:45 1992 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splpr(m,n,b,w,s2,p0,p,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      data eps/1.e-2/
      data nmax/20/

c Calcul de la valeur de la fonction de Reinsch pour p=infini
      call splri(m,n,w,rinf)
      if(rinf.le.s2)then
         irep=-6
         p0=0.
         write(6,1000)rinf
         p=(b(n-m)**2)/b(1)
         return
      endif

c Recherche du point de depart de l'iteration
      if(p0.eq.0.)then
         call splpr0(m,n,b,w,s2,p0)
      endif
      p1=p0
      niter=0

c Iterations de Newton
300   continue
      niter=niter+1
      p0=p1
      call splrs(m,n,b,w,p0,rs)
      call spldrs(m,n,b,w,p0,drs)

      p1=p0+(s2-rs)/drs

      if(abs(p1-p0)/p0.lt.eps)then
          if(p1.ge.0.)then
             irep=0
             p=p1
             p0=p1
          else
             irep=-3
             p=0.
             p0=0.
             write(6,2000)p
          endif
          return
      else
          if(niter.eq.nmax)then
             irep=-5
             p=0.
             p0=0.
             write(6,3000)p1
             return
          else
             goto 300
          endif
      endif

1000  format(' *** prein *** : s2 > valeur de la fonction ',/,
     $       '                      pour p infini = ',g15.5)
2000  format(' *** prein *** : solution negative ',/,
     $       '               : p = ',g15.5)
3000  format(' *** prein *** : nombre maximal d iterations atteint ',/,
     $       '               : valeur de p atteinte : ',g15.5)

        end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splpr0.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du point de depart de l'iteration
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     s2    : reel    : variance de l'erreur de mesure
c
c  SORTIE :
c
c     p     : reel    : valeur du parametre de lissage
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:57:24 1991
c Modified:     Fri Nov 15 15:58:30 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splpr0(m,n,b,w,s2,p)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      rs=0.
      do 1 inm=1,nm
         rs=rs+(w(inm)/b(inm))**2
1     continue
      p=sqrt(s2/(rs*n))

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splps2v.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du parametre de lissage optimal p au sens du s2 de Wahba
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     s2    : reel    : variance de l'erreur de mesure
c     p0    : reel    : valeur de p d'ou l'on demarre l'algorithme
c
c  SORTIE :
c
c     p     : reel    : valeur du parametre de lissage
c
c     irep  : entier  : compte-rendu :
c
c                        0 : OK
c                       -3 : solution < 0
c                       -5 : nombre d'iterations maximal de la methode
c                            de Newton atteint (20)
c                       -6 : s2 > valeur limite du s2 de Wahba
c
c Author:       Gerald Desroziers
c Created:      Tue Oct  8 15:49:57 1991
c Modified:     Fri Jan 10 09:11:17 1992 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splps2v(m,n,b,w,s2,p0,p,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      eps=1.e-2
      nmax=2000

c Calcul de la valeur du s2 de Wahba pour p=infini
      call spls2vi(m,n,w,rinf)
      if(rinf.le.s2)then
         irep=-6
         p0=0.
         write(6,1000)rinf
         p=(b(n-m)**2)/b(1)
         return
      endif

      p1=0.
      niter=0

c Iterations de Newton
300   continue
      niter=niter+1
      p0=p1
      call spls2v(m,n,b,w,p0,rs)
      call splds2v(m,n,b,w,p0,drs)

      p1=p0+(s2-rs)/drs

      if(abs(p1-p0)/p0.lt.eps)then
          if(p1.ge.0.)then
             irep=0
             p=p1
             p0=p1
          else
             irep=-3
             p=0.
             p0=0.
             write(6,2000)p
          endif
          return
      else
          if(niter.eq.nmax)then
             irep=-5
             p=p1
             p0=0.
             write(6,3000)p1
             return
          else
             goto 300
          endif
      endif

1000  format(' *** splps2v *** : s2 > valeur de la fonction ',/,
     $       '                      pour p infini = ',g15.5)
2000  format(' *** splps2v *** : solution negative ',/,
     $       '               : p = ',g15.5)
3000  format(' *** splps2v *** : nombre maximal d iterations atteint ',/,
     $       '               : valeur de p atteinte : ',g15.5)

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splpv.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du parametre de lissage optimal p au sens du Vm
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     s2    : reel    : variance de l'erreur de mesure
c     p0    : reel    : valeur de p d'ou l'on demarre l'algorithme
c
c  SORTIE :
c
c     p     : reel    : valeur du parametre de lissage
c
c     irep  : entier  : compte-rendu :
c
c                        0 : OK
c                       -1 : pas de minimum : f" < 0 partout
c                       -2 : passage par f" = 0
c                       -3 : solution < 0
c                       -4 : maximum
c                       -5 : nombre d'iterations maximal de la methode
c                            de Newton atteint (20)
c
c Author:       Gerald Desroziers
c Created:      Tue Oct 22 09:22:10 1991
c Modified:     Tue Oct 22 10:46:49 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splpV(m,n,b,w,p0,p,irep)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      data eps/1.e-100/
      data epsr/1.e-2/
      data nmax/20/
      data imprim/0/

* Calcul de Vm'(0) . Si Vm'(0) > 0 alors popt = 0.
      call spldV(m,n,b,w,0.,dVm)
      if(dVm.gt.0.)then
         irep=0
         p=0.
         return
      endif

* Recherche du point de depart p0 de l'iteration de Newton
      nm=n-m
      iflag=0
100   continue
      if(p0.eq.0.)then
         iflag=1
         p0=b(1)/n
         niter=0
200      continue
         niter=niter+1
         if(imprim.eq.1) write(6,900)p0
         call spld2V(m,n,b,w,p0,d2Vm)
         if(d2Vm.gt.0.)goto 250
         p0=p0*10.
         if(niter.lt.nmax)goto 200
            irep=-1
            p0=0.
            p=0.
            write(6,1000)
            return
       endif

250   continue
         niter=0
         p1=p0

300   continue
         niter=niter+1
         p0=p1
         call spldV(m,n,b,w,p0,dVm)
         call spld2V(m,n,b,w,p0,d2Vm)

         if(imprim.eq.1) write(6,906)niter,p0,dVm,d2Vm

         if(abs(d2Vm).lt.eps)then
            p0=0.
            if(iflag.eq.0)goto 100
            irep=-2
            p=p0
            write(6,2000)
            return
         endif

         p1=p0 - dVm/d2Vm

         if(imprim.eq.1) write(6,905)p1
         
         if(abs(p1-p0)/p0.lt.epsr)then
            if(p1.lt.0.)then
               p0=0.
               if(iflag.eq.0)goto 100
               irep=-3
               p=0.
               write(6,3000)p1
            else
               if(d2Vm.ge.0.)then
                  irep=0
                  p=p1
                  p0=p1
               else
                  p0=0.
                  if(iflag.eq.0)goto 100
                  irep=-4
                  p=0.
                  write(6,4000)p1
               endif
            endif
            return
         else
            if(niter.eq.nmax)then
               p0=0.
               if(iflag.eq.0)goto 100
               irep=-5
               p=p1
               write(6,5000)p1
               return
            else
               goto 300
            endif
            
         endif

 900  format(' *** splpv *** : p0 = ',g15.5)
 905  format(' *** splpv *** : p1 = ',g15.5)
 906  format(' *** splpv *** : niter = ',i3,' p = ',g15.5,' dVm = ',
     $ g15.5,' d2Vm = ',g15.5)
1000  format(' *** splpv *** : pas de minimum : d2Vm < 0 partout ')
2000  format(' *** splpv *** : passage par d2Vm = 0')
3000  format(' *** splpv *** : solution negative ',/,
     $       '              : p = ',g15.5)
4000  format(' *** splpv *** : maximum de Vm ',/,
     $       '              : p = ',g15.5)
5000  format(' *** splpv *** : nombre maximal d iterations atteint ',/,
     $       '              : valeur de p atteinte : ',g15.5)

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splr.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul des vecteurs propres de C = I - Tm c ((Tm'*Tm)-1) c Tm'
c
c  ENTREE :
c
c        nd    : entier : dimension de l'espace
c        m     : entier : nombre de monomes
c        n     : entier : nombre de mesures
c        x     : reel   : tableau (nd,n) des coordonnees des points
c        Ds    : reel   : tableau (n) des ponderations des mesures :
c                         s2(i) = Ds(i)**2 * s2
c
c  SORTIE :
c
c        iE    : entier : tableau (nd,m) des exposants des monomes
c        TTT   : reel   : tableau (m,n) = (T'm*Tm)-1 T'm
c        TT    : reel   : tableau (m,m) = (Tm'*Tm)-1
c        C     : reel   : tableau (n,n) = I - Tm' c ((Tm'*Tm)-1) c Tm
c        R1    : reel   : tableau (n,n)  des vecteurs propres de C
c        R     : reel   : tableau (nm,n) des vecteurs propres de C
c                         associes a des valeurs propres non nulles
c        irep  : entier : compte-rendu :
c
c                           0 : OK
c                          -1 : points mal disposes ( valeurs propres < 0 )
c
c  ZONE DE TRAVAIL :
c
c        Work  : reel   : tableau (nm) utilise par EISRS1
c
c  EXTERNAL :
c
c        splT  : external : de la forme splT(nd,m,n,x,Ds,iE,T)
c                             Calcul de la matrice T des monomes.
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 14:24:46 1991
c Modified:     Fri Dec 20 11:32:25 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splR(nd,nord,m,n,x,Ds,iE,TTT,TT,C,R1,R,Vp,irep
     $     ,Work,splT)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimt/impTT
      common/splimv/impVp
      common/splimr/impR

      dimension iE(nd,m)
      dimension x(nd,n)
      dimension Ds(n)
      dimension TTT(n,m)
      dimension TT(m,m)
      dimension C(n,n)
      dimension R1(n,n)
      dimension R(n-m,n)
      dimension Vp(n)
      dimension Work(n)

      external splT

      if(m.ne.0)then

         nm=n-m

c     Recherche des monomes de degre inferieur ou egal a nord-1
         call spliE(nd,nord-1,m,iE)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de splie '

c     Calcul de la matrice (Tm'*Tm)-1
         call splTT(nd,m,n,x,Ds,iE,TTT,TT,irep,splT)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de spltt '

c     Calcul de (T'm*Tm)-1 Tm'
         call mxmt(TT,m,TTT,m,R1,n)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxmt '

c     Calcul de Tm ((Tm'*Tm)-1) Tm'
         call mxaxmt(TTT,n,TT,m,C)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxaxmt '

c     Calcul de Tm ((Tm'*Tm)-1) Tm' - I
         do 10 in=1,n
            C(in,in)=C(in,in)-1.
 10      continue

c     Calcul de Proj = I - Tm ((Tm'*Tm)-1) Tm'
         call mxntr(C,C,n)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxntr '

         if(impTT.eq.1)then
            call impmat(TTT,n,m,1,n,1,m,' T ')
            call impmat(TT,m,m,1,m,1,m,' TT ')
         endif

c     Transfert de (Tm'Tm)-1 Tm' dans TTT
         call sscopy(m*n,R1,1,TTT,1)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de sscopy '

c     Calcul des vecteurs propres de I - Tm c ((Tm'*Tm)-1) c Tm'
         call eisrs1(n,C,Vp,R1,irep,Work)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de eisrs1 '

c     Impressions eventuelles
         if(impVp.eq.1)then
            call impmat(Vp,n,1,1,n,1,1,' Vp ')
         endif

c     Test du signe des valeurs propres de C
         imin=is_min(nm,Vp(m+1),1)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de is_min '
         if(Vp(m+imin).le.0.)then
            irep=-1
            write(6,1000)
            return
         endif

c     Rangement des vecteurs propres associes a des valeurs propres non nulles
c     dans R
         call sscopy(n*nm,R1(1,m+1),1,R,1)
         if(imprim.eq.1) write(6,*) ' *** splr *** : fin de sscopy '

c     Compte-rendu OK
         irep=0

      else

c     R = I
         do 20 in=1,n
            do 20 jn=1,n
               if(in.eq.jn)then
                  R(in,in)=1.
               else
                  R(in,jn)=0.
               endif
 20      continue
            
         irep=0
            
      endif

c  Calcul de (Ds-1)*R
      call mxidml(Ds,R,R,n,nm)
      if(imprim.eq.1) write(6,*) ' *** splr *** : fin de mxidml '

c  Impression de R
      if(impR.eq.1)then
         call impmat(R,n,nm,1,n,1,nm,' R ')
      endif

      return
1000  format(' *** splR *** : valeur propre < 0 de Proj ')
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splri.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la fonction de Reinsch pour p infini
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     w     : reel    : tableau (n-m) = U'R'z
c
c  SORTIE :
c
c     rs    : reel    : valeur de la fonction de Reinsch
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:58:53 1991
c Modified:     Fri Nov 15 15:59:44 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splri(m,n,w,rs)

      implicit real*8 (a-h,o-z)

      dimension w(*)

      nm=n-m
      rs=0.
      do 1 inm=1,nm
         rs=rs+w(inm)**2
1     continue
      rs=rs/n

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splrs.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la fonction de Reinsch
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     rs    : reel    : valeur de la fonction de Reinsch
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:59:55 1991
c Modified:     Fri Nov 15 16:00:54 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splrs(m,n,b,w,p,rs)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      nm=n-m
      rs=0.
      do 1 inm=1,nm
         rs=rs+(w(inm)/(b(inm)+n*p))**2
1     continue
      rs=n*rs*p**2

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spls2.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la variance d'erreur de mesure, connaissant p et bn
c
c  ENTREE :
c
c     n      :  entier  : nombre de mesures
c     p      :  reel    : valeur du parametre de lissage
c     bn     :  reel    : valeur du coefficient de normalisation
c                         de la fonction de structure
c
c  SORTIE :
c
c     s2     :  reel    : variance d'erreur de mesure
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:01:02 1991
c Modified:     Fri Nov 15 16:01:55 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spls2(n,p,bn,s2)

      implicit real*8 (a-h,o-z)

      rnor=0.
      s2=n*p*bn

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spls2v.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c
c Description:  
c
c  Calcul du s2 de Wahba
c
c  ENTREE :
c
c     m      :  entier  : nombre de monomes
c     n      :  entier  : nombre de mesures
c     bi     :  reel    : valeurs propres de R'KR
c     wi     :  reel    : U'R'z
c     p      :  reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     s2     :  reel    : valeur du s2 de Wahba
c
c Author:       Gerald Desroziers
c Created:      Thu Apr  4 16:25:17 1991
c Modified:     Tue Oct  8 14:33:50 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spls2v(m,n,bi,wi,p,s2)

      implicit real*8 (a-h,o-z)

      dimension bi(*)
      dimension wi(*)

      call splbvm(m,n,bi,wi,p,bn)

      s2=n*p*bn

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spls2vi.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du s2 de Wahba pour p infini
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     w     : reel    : tableau (n-m) = U'R'z
c
c  SORTIE :
c
c     rs    : reel    : valeur du s2 de Wahba
c
c Author:       Gerald Desroziers
c Created:      Tue Oct  8 16:28:02 1991
c Modified:     Tue Oct  8 16:30:20 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine spls2vi(m,n,w,s2vi)

      implicit real*8 (a-h,o-z)

      dimension w(*)

      nm=n-m
      s2vi=0.
      do 1 inm=1,nm
         s2vi=s2vi+w(inm)**2
1     continue
      s2vi=s2vi/nm

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splt.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la matrice T des monomes
c
c  ENTREE :
c
c     nd     : entier : dimension de l'espace
c     m      : entier : nombre de monomes
c     n      : entier : nombre de mesures
c     x      : reel   : tableau (nd,n) des coordonnees des points
c     iE     : entier : tableau (nd,m) des exposants des monomes
c
c  SORTIE :
c
c     T      : reel   : tableau (n,m) des monomes
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:02:10 1991
c Modified:     Fri Nov 15 16:03:30 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splT(nd,m,n,x,iE,T)

      implicit real*8 (a-h,o-z)

      dimension x(nd,n)
      dimension iE(nd,m)
      dimension T(n,m)

c  Calcul de T
      do 10 im=1,m
         do 10 in=1,n
            T(in,im)=1.
            do 05 id=1,nd
               if(iE(id,im).ne.0)then
                  if(x(id,in).ne.0.)then
                     T(in,im)=T(in,im)*x(id,in)**iE(id,im)
                  else
                     T(in,im)=0.
                  endif
               endif
05          continue
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spltdx.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la derivee de la matrice T des monomes
c
c  ENTREE :
c
c     nd     : entier : dimension de l'espace
c     m      : entier : nombre de monomes
c     n      : entier : nombre de mesures
c     x      : reel   : tableau (nd,n) des coordonnees des points
c     iE     : entier : tableau (nd,m) des exposants des monomes
c     idx    : entier : indice de la coordonnee suivant laquelle on derive
c
c  SORTIE :
c
c     T      : reel   : tableau (n,m) des monomes
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 16:03:44 1991
c Modified:     Fri Nov 15 16:05:00 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splTdx(nd,m,n,x,iE,idx,T)

      implicit real*8 (a-h,o-z)

      dimension x(nd,*)
      dimension iE(nd,*)
      dimension T(n,*)

c  Calcul de T
      do 10 im=1,m
         do 10 in=1,n
            T(in,im)=1.
            do 05 id=1,nd
               if(id.eq.idx)then
                  if(iE(id,im).gt.1)then
                    T(in,im)=T(in,im)*iE(id,im)*x(id,in)**(iE(id,im)-1)
                  else if(iE(id,im).lt.1)then
                    T(in,im)=0.
                  endif
               else
                  if(iE(id,im).ne.0)then
                     if(x(id,in).ne.0.)then
                        T(in,im)=T(in,im)*x(id,in)**iE(id,im)
                     else
                        T(in,im)=0.
                     endif
                  endif
               endif
05          continue
10    continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         spltt.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de (Tm'*Tm)-1
c
c  ENTREE :
c
c     nd     : entier  : dimension de l'espace
c     m      : entier  : nombre de monomes
c     n      : entier  : nombre de mesures
c     x      : reel    : tableau (nd,n) des coordonnees des points
c     Ds     : reel    : tableau (n) des ponderations des mesures :
c                        s2(i) = Ds(i)**2 * s2
c     iE     : entier  : tableau (nd*m) des exposants des monomes
c
c  SORTIE :
c
c     Tm     : reel     : tableau (m,n) des monomes
c     TT     : reel     : tableau (n,m) = (Tm'*Tm)-1
c     irep   : entier   : compte-rendu :
c
c                         -1 : points mal disposes ( valeurs propres < 0 )
c
c  EXTERNAL :
c
c     splT   : external : de la forme splT(nd,m,n,x,iE,T)
c
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 14:26:08 1991
c Modified:     Fri Dec 20 11:33:11 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splTT(nd,m,n,x,Ds,iE,Tm,TT,irep,splT)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim

      dimension Ds(n)
      dimension iE(nd,m)
      dimension Tm(n,m)
      dimension TT(m,m)
      dimension x(nd,n)

      external splT

c Calcul de la matrice T des monomes
      call splT(nd,m,n,x,iE,Tm)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de splt '

c Calcul de Tm=(Ds-1)*T
      call mxidml(Ds,Tm,Tm,n,m)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de mxidml '

c Calcul de Tm'*Tm
      call mtxm(Tm,m,Tm,n,TT,m)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de mtxm '

c Calcul de (Tm'*Tm)-1
      call smxinv(TT,m,irep)
      if (imprim.eq.1) write(6,*) ' *** spltt *** : fin de smxinv '

c Test du compte-rendu de smxinv
      if(irep.ne.0)then
        irep=-1
        write(6,1000)
      endif

      return

1000  format(' *** splTT *** : matrice TmtTm non inversible ')

      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splu.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  calcul de la matrice U des vecteurs propres de R'*K*R
c
c  ENTREE :
c
c     nd    : entier  : dimension de l'espace
c     nord  : entier  : ordre de la spline
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     x     : reel    : tableau (nd,n) des coordonnees des points
c     G     : reel    : tableau (nd,nd) des coefficients de
c                       la distance entre 2 points
c     R     : reel    : tableau (n,n-m) des vecteurs propres de C
c
c  SORTIE :
c
c     K     : reel    : tableau (n,n) des noyaux spline
c     RKR   : reel    : tableau (n-m,n-m) = R'KR
c     U     : reel    : tableau (n-m,n-m) des vecteurs propres de R'KR
c     DB    : reel    : tableau (n-m) des valeurs propres de R'KR
c
c  ZONE DE TRAVAIL :
c
c     Work  : reel    : tableau de travail (n-m) pour EISRS1
c
c  EXTERNAL :
c
c     splK  : external : de la forme splK(nd,nord,n,x,n,x,G,K)
c                        Calcul de la matrice K.
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 14:54:38 1991
c Modified:     Mon Dec  2 15:47:35 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splU(nd,nord,m,n,x,G,R,RK,RKR,U,DB,Work,splK)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimk/impK
      common/splimu/impU
      common/splimd/impDB

      dimension x(nd,n)
      dimension G(nd,nd)
      dimension R(n,n-m)
      dimension RK(n,n)
      dimension RKR(n-m,n-m)
      dimension U(n-m,n-m)
      dimension DB(n-m)
      dimension Work(n-m)

      external splK

      nm=n-m

c Calcul de la matrice K des noyaux
      call splK(nd,nord,n,x,n,x,G,RK)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de splk '
      if(impK.eq.1)then
         call impmat(RK,n,n,1,n,1,n,' K ')
      endif

c Calcul de R'*K*R
      call mtxaxm(R,nm,RK,n,RKR)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de mtxaxm '

c Calcul de la matrice U des vecteurs propres de R'*K*R
      call eisrs1(nm,RKR,DB,U,irep,Work)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de eisrs1 '

c Test du signe des valeurs propres de R'KR
      imin=is_min(nm,DB,1)
      if(imprim.eq.1) write(6,*) ' *** splu *** : fin de is_min '
      if(DB(imin).le.0.)then
         write(6,1000)
      endif

c Impressions eventuelles
      if(impU.eq.1)then
         call impmat(U,nm,nm,1,nm,1,nm,' U ')
      endif
      if(impDB.eq.1)then
         call impmat(DB,nm,1,1,nm,1,1,' DB ')
      endif

1000  format(' *** splU *** : valeur propre < 0 de R''KR ')

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splv.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  calcul de la fonction Vm(p)
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     b     : reel    : tableau (n-m) des valeurs propres de R'KR
c     w     : reel    : tableau (n-m) = U'R'z
c     p     : reel    : valeur du parametre de lissage
c
c  SORTIE :
c
c     Vm    : reel    : valeur de la fonction de Wahba
c
c Author:       Gerald Desroziers
c Created:      Thu Sep 19 11:03:12 1991
c Modified:     Thu Sep 19 11:05:11 1991 (Gerald Desroziers) desroz@xdata
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splV(m,n,b,w,p,Vm)

      implicit real*8 (a-h,o-z)

      dimension b(*)
      dimension w(*)

      data imprim/0/

      tr=0.
      Vm=0.
      nm=n-m
      do 1 inm=1,nm
         d=b(inm)+n*p
         tr=tr+1./d
         Vm=Vm + w(inm)**2 / d**2
1     continue
      Vm=n*Vm/tr**2

      if(imprim.eq.1)then
         write(6,1000)p,Vm
      endif

1000  format(' *** splV  *** : p = ',g15.5,' Vm = ',g15.5)

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splvpq.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul de la matrice Q = R*(R'KR+N*P*I)-1*R', apres avoir calcule les
c  valeurs propres de R'KR.
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     p     : reel    : valeur du parametre de lissage
c     R     : reel    : tableau (n-m,n) des vecteurs propres
c                       de I - Tm((Tm'Tm)-1)Tm'
c     U     : reel    : tableau (n-m,n-m) des vecteurs de R'KR
c     DB    : reel    : tableau (n-m) des valeurs propres de R'KR
c
c  SORTIE :
c
c     Q     : reel    : tableau (n,n) = RU((DB+n*p*I)-1)UR'
c     Q1    : reel    : tableau (n-m,n-m) = U((DB+n*p*I)-1)U
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:41:58 1991
c Modified:     Thu Dec 12 11:13:35 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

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
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         splw.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c
c  Calcul du vecteur U'*R'*z
c
c  ENTREE :
c
c     m     : entier  : nombre de monomes
c     n     : entier  : nombre de mesures
c     z     : reel    : tableau (n) des mesures
c     R     : reel    : tableau (n,n-m) des vecteurs propres de C
c     U     : reel    : tableau (n-m,n-m) des vecteurs propres de R'KR
c
c  SORTIE :
c
c     Rz    : reel    : tableau (m) = R'z
c     w     : reel    : tableau (n-m) = U'R'z
c
c Author:       Gerald Desroziers
c Created:      Wed Jun 19 15:08:43 1991
c Modified:     Mon Dec  2 15:49:16 1991 (Desroziers Gerald) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine splw(m,n,z,R,U,w,Rz)

      implicit real*8 (a-h,o-z)

      common/splimp/imprim
      common/splimw/impw

      dimension z(n)
      dimension R(n,n-m)
      dimension U(n-m,n-m)
      dimension Rz(n-m)
      dimension w(n-m)

      nm=n-m

c Calcul de R'*Z
      call mtxm(R,nm,z,n,Rz,1)
      if(imprim.eq.1) write(6,*) ' *** splw *** : fin de mtxm '

c Calcul de U'R'Z
      call mtxm(U,nm,Rz,nm,w,1)
      if(imprim.eq.1) write(6,*) ' *** splw *** : fin de mtxm '
      
      if(impw.eq.1)then
         call impmat(w,nm,1,1,nm,1,1,' w ')
      endif

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         sset.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:16:40 1991
c Modified:     Fri Nov 15 15:16:51 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine sset(n,sa,sx,incx)

      implicit real*8 (a-h,o-z)

      dimension sx(incx,n)

      do 100 i=1,n
         sx(1,i) = sa
100   continue

      return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Ftn-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         tql2_2.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:16:17 1991
c Modified:     Fri Nov 15 15:16:21 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine tql2_2(n,d,e,z,ierr)

      implicit real*8 (a-h,o-z)

      integer i,j,k,l,m,ii,n,mml,ierr
      dimension d(n)
      dimension e(n)
      dimension z(n,n)
      real*8 machep

      machep=2.**(-52)
      ierr = 0
      if (n .eq. 1) go to 1001
      do 100 i = 2, n
  100 e(i-1) = e(i)
      f = 0.0
      b = 0.0
      e(n) = 0.0
      do 240 l = 1, n
         j = 0
         h = machep * (abs(d(l)) + abs(e(l)))
         if (b .lt. h) b = h
         do 110 m = l, n
            if (abs(e(m)) .le. b) go to 120
  110    continue
  120    if (m .eq. l) go to 220
  130    if (j .eq. 30) go to 1000
         j = j + 1
         p = (d(l+1) - d(l)) / (2.0 * e(l))
         r = sqrt(p*p+1.0)
         h = d(l) - e(l) / (p + sign(r,p))
         do 140 i = l, n
  140    d(i) = d(i) - h
         f = f + h
         p = d(m)
         c = 1.0
         s = 0.0
         mml = m - l
         do 200 ii = 1, mml
            i = m - ii
            g = c * e(i)
            h = c * p
            if (abs(p) .lt. abs(e(i))) go to 150
            c = e(i) / p
            r = sqrt(c*c+1.0)
            e(i+1) = s * p * r
            s = c / r
            c = 1.0 / r
            go to 160
  150       c = p / e(i)
            r = sqrt(c*c+1.0)
            e(i+1) = s * e(i) * r
            s = 1.0 / r
            c = c * s
  160       p = c * d(i) - s * g
            d(i+1) = h + s * (c * g + s * d(i))
            do 180 k = 1, n
               h = z(k,i+1)
               z(k,i+1) = s * z(k,i) + c * h
               z(k,i) = c * z(k,i) - s * h
  180       continue
  200    continue
         e(l) = s * p
         d(l) = c * p
         if (abs(e(l)) .gt. b) go to 130
  220    d(l) = d(l) + f
  240 continue
      do 300 ii = 2, n
         i = ii - 1
         k = i
         p = d(i)
         do 260 j = ii, n
            if (d(j) .ge. p) go to 260
            k = j
            p = d(j)
  260    continue
         if (k .eq. i) go to 300
         d(k) = d(i)
         d(i) = p
         do 280 j = 1, n
            p = z(j,i)
            z(j,i) = z(j,k)
            z(j,k) = p
  280    continue
  300 continue
      go to 1001
 1000 ierr = l
 1001 return
      end
!-----------------------------------------------------------------
!--------------- special set of characters for SCCS information
!-----------------------------------------------------------------
!      @(#) Lib:/mesonh/dev43/splines/s.splines.f, Version:1.2.1.9, Date:02/02/04, Last modified:01/09/21
!-----------------------------------------------------------------
c -*-Fortran-*-
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c File:         tred2.f
c RCS:          $Header: splines.f,v 1.12 2003/01/16 15:59:28 payart Exp $
c Description:  
c Author:       Gerald Desroziers
c Created:      Fri Nov 15 15:15:29 1991
c Modified:     Fri Nov 15 15:15:39 1991 (Gerald Desroziers) desroz@tmn1
c Language:     Fortran
c Package:      N/A
c Status:       Experimental (Do Not Distribute)
c
c (C) Copyright 1991, Meteo-France MME/MAD, all rights reserved.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      subroutine tred2(n,a,d,e,z)

      implicit real*8 (a-h,o-z)

      integer i,j,k,l,ii,n,jp1
      dimension a(n,n)
      dimension d(n)
      dimension e(n)
      dimension z(n,n)

      do 100 i = 1, n
         do 100 j = 1, i
            z(i,j) = a(i,j)
  100 continue
      if (n .eq. 1) go to 320
      do 300 ii = 2, n
         i = n + 2 - ii
         l = i - 1
         h = 0.0
         scale = 0.0
         if (l .lt. 2) go to 130
         do 120 k = 1, l
  120    scale = scale + abs(z(i,k))
         if (scale .ne. 0.0) go to 140
  130    e(i) = z(i,l)
         go to 290
  140    do 150 k = 1, l
            z(i,k) = z(i,k) / scale
            h = h + z(i,k) * z(i,k)
  150    continue
         f = z(i,l)
         g = -sign(sqrt(h),f)
         e(i) = scale * g
         h = h - f * g
         z(i,l) = f - g
         f = 0.0
         do 240 j = 1, l
            z(j,i) = z(i,j) / (scale * h)
            g = 0.0
            do 180 k = 1, j
  180       g = g + z(j,k) * z(i,k)
            jp1 = j + 1
            if (l .lt. jp1) go to 220
            do 200 k = jp1, l
  200       g = g + z(k,j) * z(i,k)
  220       e(j) = g / h
            f = f + e(j) * z(i,j)
  240    continue
         hh = f / (h + h)
         do 260 j = 1, l
            f = z(i,j)
            g = e(j) - hh * f
            e(j) = g
            do 260 k = 1, j
               z(j,k) = z(j,k) - f * e(k) - g * z(i,k)
  260    continue
         do 280 k = 1, l
  280    z(i,k) = scale * z(i,k)
  290    d(i) = h
  300 continue
  320 d(1) = 0.0
      e(1) = 0.0
      do 500 i = 1, n
         l = i - 1
         if (d(i) .eq. 0.0) go to 380
         do 360 j = 1, l
            g = 0.0
            do 340 k = 1, l
  340       g = g + z(i,k) * z(k,j)
            do 360 k = 1, l
               z(k,j) = z(k,j) - g * z(k,i)
  360    continue
  380    d(i) = z(i,i)
         z(i,i) = 1.0
         if (l .lt. 1) go to 500
         do 400 j = 1, l
            z(i,j) = 0.0
            z(j,i) = 0.0
  400    continue
  500 continue

      return
      end
