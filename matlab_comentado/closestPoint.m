function [id, d] = closestPoint(M, Q)
% (COMENTADO LINEA POR LINEA)
% CLOSESTPOINT  Nearest point of a point set to each query (exact), base MATLAB.
%   id = closestPoint(M, Q)      drop-in for vtkClosestPoint(M, Q) / ClosestElement on point sets
%   [id, d] = closestPoint(...)  also the Euclidean distances
%   M : struct with field xyz (Np x 3), or Np x 3 matrix.   Q : Nq x 3 queries.
%   Uses knnsearch (k-d tree) if the Statistics Toolbox is available. Otherwise: uniform grid
%   (~2 points per occupied cell, also for surface point sets) searched in Chebyshev rings of
%   cells around each query. After ring r every unvisited point is farther than r*h, so a
%   query stops when its best distance is <= r*h (exact). Queries still open after a few
%   rings (far from the set) continue on a 2x coarser grid, so far queries stay cheap.
%
% Resumen: para cada punto de Q busca el punto mas cercano de M. Si hay
% knnsearch la usa; si no, mete los puntos en una rejilla de cubos y busca en
% "anillos" de cubos cada vez mas lejanos alrededor de cada consulta.

% Puntos de referencia X (de un struct o una matriz).
if isstruct(M), X = M.xyz; else, X = M; end
% Todo en double; Nq consultas, N puntos.
X = double(X);  Q = double(Q);  Nq = size(Q,1);  N = size(X,1);
% Resultado inicial: indice 0 y distancia infinita.
id = zeros(Nq,1);  d = inf(Nq,1);
% Nada que buscar si alguno esta vacio.
if Nq == 0 || N == 0, return; end
% Con la Statistics Toolbox: k-d tree de knnsearch y listo.
if exist('knnsearch', 'file') == 2 && license('test', 'Statistics_Toolbox')
    [id, d] = knnsearch(X, Q);  return
end

% initial cell size: ~2 points per occupied cell
% Esquina inferior y tamano de la caja que contiene X (con un minimo para
% no dividir entre 0 si los puntos son planos).
lo  = min(X, [], 1);  ext = max(X, [], 1) - lo;  ext = max(ext, max([ext 1e-12])*1e-3);
% Lado de cubo inicial para que haya ~2 puntos por cubo si llenaran la caja.
h   = (prod(ext)/N*2)^(1/3);
% Ajuste del lado (hasta 6 intentos):
for it = 1:6
    % Si la rejilla tendria demasiados cubos, se agranda el lado.
    while prod(floor(ext/h) + 1) > 8*N + 1000, h = 1.25*h; end
    % Cuenta cuantos cubos quedan ocupados.
    [~, ~, occ] = buildgrid(X, lo, ext, h);
    % Si hay al menos 1.5 puntos por cubo ocupado, esta bien.
    if N/occ >= 1.5, break; end
    % Si no (p. ej. puntos sobre una superficie), se agranda el lado.
    h = h*sqrt(2*occ/N);                                   % surfaces: occupied cells ~ 1/h^2
end

% Consultas aun sin resolver: todas.
act = (1:Nq).';                                            % open queries
% Mientras queden consultas abiertas...
while ~isempty(act)
    % ...se arma la rejilla con el lado actual...
    [nc, ord, ~, ptr] = buildgrid(X, lo, ext, h);
    % ...si la rejilla ya es muy gruesa (<= 4 cubos por lado) se busca hasta el final...
    last = all(nc <= 4);                                   % coarsest level: search to the end
    % ...si no, solo 3 anillos de cubos alrededor de cada consulta.
    [ia, da, done] = gridsearch(X, Q(act,:), lo, h, nc, ord, ptr, ifelse(last, inf, 3));
    % Se guardan los resultados que mejoran lo anterior.
    better = da < d(act);
    id(act(better)) = ia(better);  d(act(better)) = da(better);
    % Quedan abiertas las que no se pudieron confirmar.
    act = act(~done);
    % Siguiente nivel con cubos el doble de grandes.
    h = 2*h;
end
end

function [nc, ord, occ, ptr] = buildgrid(X, lo, ext, h)
% Rejilla de cubos de lado h: cubos por eje (nc), puntos ordenados por cubo
% (ord), cubos ocupados (occ) y donde empieza cada cubo en ord (ptr).
N  = size(X,1);  nc = floor(ext/h) + 1;  key = zeros(N,1);
% Por bloques de 2 millones de puntos (para no usar demasiada memoria)...
for i0 = 1:2e6:N
    r = i0:min(i0 + 2e6 - 1, N);
    % ...el cubo (ix, iy, iz) de cada punto, limitado a la rejilla...
    c = min(max(floor((X(r,:) - lo)/h), 0), nc - 1);
    % ...y un numero unico de cubo.
    key(r) = c(:,1) + nc(1)*(c(:,2) + nc(2)*c(:,3));
end
% Puntos ordenados por cubo.
[key, ord] = sort(key);
% Numero de cubos distintos ocupados.
occ = 1 + nnz(diff(key));
% ptr(k+1) = cuantos puntos hay en cubos anteriores al k (inicio del cubo k en ord).
if nargout > 3, ptr = [0; cumsum(accumarray(key + 1, 1, [prod(nc) 1]))]; end
end

function [id, d, done] = gridsearch(X, Q, lo, h, nc, ord, ptr, rmax)
% exact ring search; done(q) = true when no unvisited point can be closer
% Busqueda por anillos: en el anillo r se revisan los cubos a distancia r
% (en cubos) del cubo de la consulta.
Nq = size(Q,1);  id = zeros(Nq,1);  d = inf(Nq,1);  done = false(Nq,1);
% Consultas por bloques de 200 mil.
for b0 = 1:2e5:Nq
    qb  = (b0:min(b0 + 2e5 - 1, Nq)).';
    % Cubo de cada consulta.
    cq  = min(max(floor((Q(qb,:) - lo)/h), 0), nc - 1);
    % Consultas abiertas del bloque.
    act = (1:numel(qb)).';
    % Anillos 0, 1, 2, ... hasta rmax.
    for r = 0:min(rmax, max(nc))
        % Desplazamientos del anillo r; bs = cuantas consultas procesar a la
        % vez para no pasar de ~5 millones de pares.
        O = shell(r);  nO = size(O,1);  bs = max(1, floor(5e6/nO));
        for o0 = 1:bs:numel(act)
            a  = act(o0:min(o0 + bs - 1, end));
            % Todos los cubos (consulta + desplazamiento) a revisar.
            C  = reshape(permute(cq(a,:), [3 1 2]) + permute(O, [1 3 2]), [], 3);   % query-major
            % Que consulta corresponde a cada cubo.
            qi = repelem(a, nO);                                   % -> qi stays sorted below
            % Solo los cubos dentro de la rejilla.
            in = all(C >= 0 & C < nc, 2);
            % Numero de cubo y su consulta.
            k  = C(in,1) + nc(1)*(C(in,2) + nc(2)*C(in,3));  qi = qi(in);
            % Puntos en cada cubo; se quedan solo los cubos no vacios.
            n  = ptr(k+2) - ptr(k+1);  keep = n > 0;
            k  = k(keep);  qi = qi(keep);  n = n(keep);
            if isempty(n), continue; end
            % Indices de todos los puntos de esos cubos (uno por par consulta-punto).
            p  = ord(repelem(ptr(k+1) - cumsum([0; n(1:end-1)]), n) + (1:sum(n)).');
            qi = repelem(qi, n);
            % Distancia al cuadrado de cada par.
            d2 = sum((X(p,:) - Q(qb(qi),:)).^2, 2);
            % Minimo por consulta.
            m  = accumarray(qi, d2, [], @min);                    % per-query minimum, O(n)
            % Pares que alcanzan el minimo; se queda el primero de cada consulta.
            w  = find(d2 <= m(qi));                                % qi(w) is non-decreasing
            w  = w([true; diff(qi(w)) ~= 0]);                      % first minimiser per query
            qi = qi(w);  d2 = sqrt(d2(w));  p = p(w);
            % Actualiza si mejora lo encontrado en anillos anteriores.
            g  = qb(qi);  better = d2 < d(g);
            d(g(better)) = d2(better);  id(g(better)) = p(better);
        end
        % Una consulta termina si su mejor distancia es <= r*h (ningun punto
        % fuera de los anillos revisados puede estar mas cerca) o si ya se
        % reviso toda la rejilla.
        fin = d(qb(act)) <= r*h | r >= max(nc);
        done(qb(act(fin))) = true;  act = act(~fin);
        if isempty(act), break; end
    end
end
end

function O = shell(r)
% Desplazamientos (en cubos) que forman la "capa" de un cubo de radio r.
if r == 0, O = [0 0 0]; return; end
% Todos los desplazamientos en el cubo [-r, r]^3...
[i, j, k] = ndgrid(-r:r);
O = [i(:) j(:) k(:)];
% ...menos los interiores: solo los que tienen alguna coordenada = +-r.
O = O(max(abs(O), [], 2) == r, :);
end

function o = ifelse(c, a, b)
% Operador condicional: a si c es verdadero, b si no.
if c, o = a; else, o = b; end
end
