function matpower_n1(casefile, outdir, part, parts)
% MATPOWER_N1  The reference for Kron's N-1 check: MATPOWER's own answer to every branch outage.
%
%   matpower_n1(casefile, outdir, part, parts)
%
% For each branch in service (rows part:parts:end of them, so several Octave
% processes can share a case), the branch is taken out, the part of the grid
% still connected to a reference (slack) bus is kept (find_islands /
% extract_islands) and solved with runpf: Newton-Raphson to 1e-10 pu, no
% generator Q limits, started from the solved base case (as an operator's tool
% would: the voltages stored in a case file can be far from its solution, and
% from those Newton-Raphson can land on a second, low-voltage solution).
% The base case (no branch out) is row 0 of part 1.
%
% Written to outdir, one pair of files per part:
%   <case>.<part>.meta.csv   k (branch row, 1-based; 0 = base case), success,
%                            iterations, buses cut off
%   <case>.<part>.vm.f64     one row of float64 per line of the csv: |V| of every
%                            bus in file order, NaN where the bus is cut off or
%                            the load flow did not converge
  define_constants;
  if nargin < 3, part = 1; parts = 1; end
  mpopt = mpoption('verbose', 0, 'out.all', 0, 'pf.tol', 1e-10, 'pf.nr.max_it', 30);
  mpc = loadcase(casefile);
  [~, name] = fileparts(casefile);
  base = runpf(mpc, mpopt);
  if base.success, mpc.bus(:, [VM VA]) = base.bus(:, [VM VA]); end
  nb = size(mpc.bus, 1);
  row = sparse(mpc.bus(:, BUS_I), 1, 1:nb);          % bus number -> row
  on = find(mpc.branch(:, BR_STATUS) ~= 0);
  ks = on(part:parts:end)';
  if part == 1, ks = [0 ks]; end
  fm = fopen(fullfile(outdir, sprintf('%s.%d.meta.csv', name, part)), 'w');
  fv = fopen(fullfile(outdir, sprintf('%s.%d.vm.f64', name, part)), 'w');
  fprintf(fm, 'k,success,iterations,cut\n');
  for k = ks
    m = mpc;
    if k > 0, m.branch(k, BR_STATUS) = 0; end
    vm = nan(nb, 1);
    ok = 0; it = 0; ncut = 0;
    try
      [groups, isolated] = find_islands(m);
      keep = {};
      for g = 1:numel(groups)
        if any(m.bus(groups{g}, BUS_TYPE) == REF), keep{end + 1} = groups{g}; end
      end
      live = [keep{:}];
      ncut = nb - numel(live);
      if ncut > 0, m = extract_islands(m, keep, 1:numel(keep)); end
      r = runpf(m, mpopt);
      ok = r.success;
      it = r.iterations;
      if ok, vm(full(row(r.bus(:, BUS_I)))) = r.bus(:, VM); end
    catch
      ok = 0;
    end
    fprintf(fm, '%d,%d,%d,%d\n', k, ok, it, ncut);
    fwrite(fv, vm, 'double');
  end
  fclose(fm); fclose(fv);
end
