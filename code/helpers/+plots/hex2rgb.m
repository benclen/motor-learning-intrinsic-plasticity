function rgb = hex2rgb(hex)
%HEX2RGB Convert hexadecimal color string to RGB triplet
%   RGB = HEX2RGB(HEX) converts a hexadecimal color string (e.g., '#FF5733'
%   or 'FF5733') to a 1x3 RGB triplet with values in the range [0, 1].
%
%   Example:
%       rgb = hex2rgb('#FF5733');  % Returns [1.0, 0.341, 0.2]

    % Remove '#' if present
    if hex(1) == '#'
        hex = hex(2:end);
    end

    % Convert hex to RGB
    rgb = [hex2dec(hex(1:2)), hex2dec(hex(3:4)), hex2dec(hex(5:6))] / 255;
end
