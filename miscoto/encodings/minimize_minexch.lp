% Copyright (C) 2018-2021 Clémence Frioux & Arnaud Belcour - Inria Dyliss - Pleiade
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU Lesser General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.

% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
% GNU Lesser General Public License for more details.

% You should have received a copy of the GNU Lesser General Public License
% along with this program. If not, see <http://www.gnu.org/licenses/>

% Select symbionts and add minimze options
% Ensure the minimality of the set of bacteria, unproducible targets and exchanged


{chosen_bacteria(B) : bacteria(B)}.
#minimize { 1@3,M : unproducible_target(M) ; 0@3 }.
#minimize { 1@2,B : chosen_bacteria(B) ; 0@2 }.
#minimize { 1@1,N,C,O1,O : exchanged(N,C,O1,O) ; 0@1 }.