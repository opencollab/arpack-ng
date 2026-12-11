      program complex_ncv
c
c     Check that cneupd and zneupd accept NCV = NEV + 1.
c     A = diag(1,...,10), NEV = 5, NCV = 6: the expected Ritz values
c     are 10, 9, 8, 7 and 6.
c
      implicit none
      integer          n, nev, ncv, lworkl
      parameter        (n = 10, nev = 5, ncv = 6,
     &                  lworkl = 3*ncv**2 + 5*ncv)
      integer          iparam(11), ipntr(14), ido, info, i, j, pass
      logical          select(ncv), failed
      Complex          resid(n), v(n,ncv), workd(3*n), workl(lworkl),
     &                 workev(2*ncv), d(nev), y(n)
      Real             rwork(ncv), tol, scnrm2
      Complex*16       zresid(n), zv(n,ncv), zworkd(3*n),
     &                 zworkl(lworkl), zworkev(2*ncv), zd(nev), zy(n)
      Double precision zrwork(ncv), ztol, dznrm2
      external         scnrm2, dznrm2
c
      failed = .false.
      do 50 pass = 1, 2
         ido = 0
         info = 1
         tol = 0.0E+0
         ztol = 0.0D+0
         do 10 i = 1, n
            resid(i) = cmplx(real(i))
            zresid(i) = dcmplx(dble(i))
   10    continue
         do 20 i = 1, 11
            iparam(i) = 0
   20    continue
         iparam(1) = 1
         iparam(3) = 100
         iparam(7) = 1
c
   30    continue
         if (pass .eq. 1) then
            call cnaupd(ido, 'I', n, 'LM', nev, tol, resid, ncv, v, n,
     &                  iparam, ipntr, workd, workl, lworkl, rwork,
     &                  info)
         else
            call znaupd(ido, 'I', n, 'LM', nev, ztol, zresid, ncv, zv,
     &                  n, iparam, ipntr, zworkd, zworkl, lworkl,
     &                  zrwork, info)
         end if
         if (ido .eq. -1 .or. ido .eq. 1) then
            do 40 i = 1, n
               if (pass .eq. 1) workd(ipntr(2)+i-1) =
     &            real(i)*workd(ipntr(1)+i-1)
               if (pass .eq. 2) zworkd(ipntr(2)+i-1) =
     &            dble(i)*zworkd(ipntr(1)+i-1)
   40       continue
            go to 30
         end if
         if (info .ne. 0 .or. iparam(5) .ne. nev) then
            print *, ' Error with _naupd, info = ', info
            stop 1
         end if
c
         if (pass .eq. 1) then
            call cneupd(.true., 'A', select, d, v, n, (0.0E+0,0.0E+0),
     &                  workev, 'I', n, 'LM', nev, tol, resid, ncv, v,
     &                  n, iparam, ipntr, workd, workl, lworkl, rwork,
     &                  info)
         else
            call zneupd(.true., 'A', select, zd, zv, n,
     &                  (0.0D+0,0.0D+0), zworkev, 'I', n, 'LM', nev,
     &                  ztol, zresid, ncv, zv, n, iparam, ipntr,
     &                  zworkd, zworkl, lworkl, zrwork, info)
         end if
         if (info .ne. 0) then
            print *, ' Error with _neupd, info = ', info
            stop 1
         end if
c
c        Check the Ritz values and the residuals |A*x - lambda*x|.
c
         do 45 j = 1, nev
            do 44 i = 1, n
               if (pass .eq. 1) y(i) = (real(i) - d(j))*v(i,j)
               if (pass .eq. 2) zy(i) = (dble(i) - zd(j))*zv(i,j)
   44       continue
            if (pass .eq. 1) then
               print *, ' Single Ritz value: ', d(j)
               if (.not. (abs(d(j) - real(11-j)) .le. 1.0E-4 .and.
     &             scnrm2(n, y, 1) .le. 1.0E-4)) failed = .true.
            else
               print *, ' Double Ritz value: ', zd(j)
               if (.not. (abs(zd(j) - dble(11-j)) .le. 1.0D-10 .and.
     &             dznrm2(n, zy, 1) .le. 1.0D-10)) failed = .true.
            end if
   45    continue
   50 continue
      if (failed) then
         print *, ' Error: expected Ritz values 10, 9, 8, 7 and 6'
         stop 1
      end if
      end
