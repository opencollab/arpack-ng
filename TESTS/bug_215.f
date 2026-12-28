      program bug_215
c
c     The starting vector must not become zero when OP maps it to zero
c     (standard case).
c
c     icase = 1: A = 0, random starting vector
c     icase = 2: Laplacian of a path graph, starting vector of ones,
c                which is in the null space of A
c     icase = 3: same matrix, the starting vector itself is zero and
c                info = -9 is expected
c
      integer           icase
      logical           ok
c
      ok = .true.
      do 10 icase = 1, 3
         call check ('dsaupd', icase, ok)
         call check ('dnaupd', icase, ok)
 10   continue
      if (.not. ok) stop 1
      end
c
c-----------------------------------------------------------------------
c
      subroutine check (name, icase, ok)
      character*6       name
      integer           icase
      logical           ok
c
      integer           n, nev, ncv, lworkl
      parameter         (n = 30, nev = 3, ncv = 12,
     &                   lworkl = 3*ncv*ncv + 6*ncv)
      Double precision
     &                  resid(n), v(n,ncv), workd(3*n), workl(lworkl),
     &                  workev(3*ncv), d(nev+1), di(nev+1), ax(n),
     &                  tol, sigma, err, diff, exact, start, pi
      integer           iparam(11), ipntr(14), ido, info, ierr, i, j,
     &                  k, nev1
      logical           select(ncv)
      Double precision
     &                  ddot
      external          ddot
c
      start = 1.0D+0
      if (icase .eq. 3) start = 0.0D+0
      do 10 i = 1, n
         resid(i) = start
 10   continue
      info      = min(icase - 1, 1)
      ido       = 0
      tol       = 0.0D+0
      sigma     = 0.0D+0
      iparam(1) = 1
      iparam(3) = 300
      iparam(7) = 1
c
 20   continue
      if (name .eq. 'dsaupd') then
         call dsaupd (ido, 'I', n, 'LM', nev, tol, resid, ncv, v, n,
     &                iparam, ipntr, workd, workl, lworkl, info)
      else
         call dnaupd (ido, 'I', n, 'LM', nev, tol, resid, ncv, v, n,
     &                iparam, ipntr, workd, workl, lworkl, info)
      end if
      if (ido .eq. -1 .or. ido .eq. 1) then
         call av (icase, n, workd(ipntr(1)), workd(ipntr(2)))
         go to 20
      end if
c
      if (icase .eq. 3) then
         print *, name, ' case', icase, ' info =', info
         if (info .ne. -9) ok = .false.
         return
      end if
      if (info .ne. 0 .or. iparam(5) .lt. nev) then
         print *, name, ' case', icase, ' info =', info,
     &            ' nconv =', iparam(5)
         ok = .false.
         return
      end if
c
c     dneupd may increase its argument nev
c
      nev1 = nev
      if (name .eq. 'dsaupd') then
         call dseupd (.true., 'A', select, d, v, n, sigma, 'I', n, 'LM',
     &                nev1, tol, resid, ncv, v, n, iparam, ipntr, workd,
     &                workl, lworkl, ierr)
      else
         call dneupd (.true., 'A', select, d, di, v, n, sigma, sigma,
     &                workev, 'I', n, 'LM', nev1, tol, resid, ncv, v, n,
     &                iparam, ipntr, workd, workl, lworkl, ierr)
      end if
c
      if (ierr .ne. 0) then
         print *, name, ' case', icase, ' eupd info =', ierr
         ok = .false.
         return
      end if
c
c     Largest error of the eigenvalues, of A*v - d*v and of v'*v - I.
c     The order of the eigenvalues is not checked.
c
      pi  = 4.0D+0*atan(1.0D+0)
      err = 0.0D+0
      do 50 j = 1, nev
         diff = abs(d(j))
         if (icase .eq. 2) then
            diff = 4.0D+0
            do 25 k = 1, nev
               exact = 2.0D+0 + 2.0D+0*cos(k*pi/n)
               diff  = min(diff, abs(d(j) - exact))
 25         continue
         end if
         err = max(err, diff)
         call av (icase, n, v(1,j), ax)
         do 30 i = 1, n
            err = max(err, abs(ax(i) - d(j)*v(i,j)))
 30      continue
         do 40 i = 1, j
            exact = 0.0D+0
            if (i .eq. j) exact = 1.0D+0
            err = max(err, abs(ddot(n, v(1,i), 1, v(1,j), 1) - exact))
 40      continue
 50   continue
      print *, name, ' case', icase, ' error =', err
      if (.not. (err .le. 1.0D-10)) ok = .false.
      end
c
c-----------------------------------------------------------------------
c
      subroutine av (icase, n, x, y)
      integer           icase, n, i
      Double precision
     &                  x(n), y(n)
c
      do 10 i = 1, n
         y(i) = 0.0D+0
 10   continue
      if (icase .eq. 1) return
      do 20 i = 1, n-1
         y(i)   = y(i)   + x(i)   - x(i+1)
         y(i+1) = y(i+1) + x(i+1) - x(i)
 20   continue
      end
