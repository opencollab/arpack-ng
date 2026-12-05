      program real_shift_invert
c
c     A has the block [0,-1;1,0] and diagonal entries 3,4. Its spectrum
c     is {+i,-i,3,4}. In both regular and real shift-invert modes, the
c     first two columns of Z must encode the vector for +i, regardless
c     of the order of the returned conjugate eigenvalues.
c
      implicit none
      integer          n, nev, ncv, lworkl
      parameter        (n = 4, nev = 2, ncv = 4,
     &                  lworkl = 3*ncv*ncv+6*ncv)
      integer          iparam(11), ipntr(14), ido, info, i, mode,
     &                 pass, positive
      character(2)     which
      logical          select(ncv), failed
      real             resid(n), v(n,ncv), workd(3*n), workl(lworkl),
     &                 dr(nev+1), di(nev+1), z(n,nev+1), workev(3*ncv)
      double precision dresid(n), dv(n,ncv), dworkd(3*n),
     &                 dworkl(lworkl), ddr(nev+1), ddi(nev+1),
     &                 dz(n,nev+1), dworkev(3*ncv), x(n), y(n),
     &                 rnorm, vnorm
      complex(kind(1.0D+0)) vec(n), av(n), lambda
c
      failed = .false.
      do 80 pass = 1, 2
         do 70 mode = 1, 3, 2
            ido = 0
            info = 1
            do 10 i = 1, n
               resid(i) = real(i)
               dresid(i) = dble(i)
   10       continue
            iparam = 0
            iparam(1) = 1
            iparam(3) = 100
            iparam(7) = mode
            which = 'SM'
            if (mode .eq. 3) which = 'LM'
c
   20       continue
            if (pass .eq. 1) then
               call snaupd (ido, 'I', n, which, nev, 1.0E-6, resid,
     &                      ncv, v, n, iparam, ipntr, workd, workl,
     &                      lworkl, info)
            else
               call dnaupd (ido, 'I', n, which, nev, 1.0D-6, dresid,
     &                      ncv, dv, n, iparam, ipntr, dworkd, dworkl,
     &                      lworkl, info)
            end if
            if (ido .eq. -1 .or. ido .eq. 1) then
               do 30 i = 1, n
                  if (pass .eq. 1) then
                     x(i) = dble(workd(ipntr(1)+i-1))
                  else
                     x(i) = dworkd(ipntr(1)+i-1)
                  end if
   30          continue
               if (mode .eq. 1) then
                  y(1) = -x(2)
                  y(2) = x(1)
                  y(3) = 3.0D+0*x(3)
                  y(4) = 4.0D+0*x(4)
               else
c                 Exact inverse of A - 0.5*I.
                  y(1) = (-0.5D+0*x(1)+x(2))/1.25D+0
                  y(2) = (-x(1)-0.5D+0*x(2))/1.25D+0
                  y(3) = x(3)/2.5D+0
                  y(4) = x(4)/3.5D+0
               end if
               do 40 i = 1, n
                  if (pass .eq. 1) then
                     workd(ipntr(2)+i-1) = real(y(i))
                  else
                     dworkd(ipntr(2)+i-1) = y(i)
                  end if
   40          continue
               go to 20
            end if
            if (ido .ne. 99 .or. info .ne. 0 .or.
     &          iparam(5) .ne. nev) stop 2
c
            if (pass .eq. 1) then
               call sneupd (.true., 'A', select, dr, di, z, n,
     &                      0.5E+0, 0.0E+0, workev, 'I', n, which,
     &                      nev, 1.0E-6, resid, ncv, v, n, iparam,
     &                      ipntr, workd, workl, lworkl, info)
               ddr(1:nev) = dble(dr(1:nev))
               ddi(1:nev) = dble(di(1:nev))
               dz(:,1:nev) = dble(z(:,1:nev))
            else
               call dneupd (.true., 'A', select, ddr, ddi, dz, n,
     &                      0.5D+0, 0.0D+0, dworkev, 'I', n, which,
     &                      nev, 1.0D-6, dresid, ncv, dv, n, iparam,
     &                      ipntr, dworkd, dworkl, lworkl, info)
            end if
            if (info .ne. 0) stop 2
            if (.not. (maxval(abs(ddr(1:nev))) .lt. 1.0D-4 .and.
     &          maxval(abs(abs(ddi(1:nev))-1.0D+0)) .lt. 1.0D-4
     &          .and. ddi(1)*ddi(2) .lt. 0.0D+0)) stop 2
c
c           Decode the documented vector for the positive imaginary
c           eigenvalue, without assuming an order for DI.
            positive = maxloc(ddi(1:nev), 1)
            lambda = cmplx(ddr(positive), ddi(positive), kind(1.0D+0))
            vec = cmplx(dz(:,1), dz(:,2), kind(1.0D+0))
            av(1) = -vec(2)
            av(2) = vec(1)
            av(3) = 3.0D+0*vec(3)
            av(4) = 4.0D+0*vec(4)
            vnorm = sqrt(sum(abs(vec)**2))
            if (.not. (vnorm .gt. 0.9D+0 .and.
     &                 vnorm .lt. 1.1D+0)) stop 2
            rnorm = sqrt(sum(abs(av-lambda*vec)**2))/vnorm
            print *, ' Precision = ', pass, ' mode = ', mode,
     &               ' vector residual = ', rnorm
            if (.not. (rnorm .lt. 1.0D-4)) failed = .true.
   70    continue
   80 continue
      if (failed) then
         print *, ' Error: Z must encode the positive imaginary vector'
         stop 1
      end if
      end
