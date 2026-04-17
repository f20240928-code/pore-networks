function network = interfaceThroatGenerator(network)
% -------------------------------------------------------------
% interfaceThroatGenerator
%
% Creates throats connecting porous top face to
% boundary first layer.
%
% Uses:
%   network.static.boundary.interfaceMap
%
% Stores:
%   network.static.interface.Nt
%   network.static.interface.Throats
%
% Only Nt x 2 matrix.
% -------------------------------------------------------------

    interfaceMap = network.static.boundary.interfaceMap;

    Nt_i = size(interfaceMap,1);

    Throats_i = zeros(Nt_i, 2, 'uint32');

    for t = 1:Nt_i
        Throats_i(t,:) = interfaceMap(t,:);
    end

    network.static.interface.Nt = Nt_i;
    network.static.interface.Throats = Throats_i;
    network.static.interface.poreCoordinates = interfaceMap ; 
end