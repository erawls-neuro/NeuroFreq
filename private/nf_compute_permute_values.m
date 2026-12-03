function yes=nf_compute_permute_values(a)
% NF_COMPUTE_PERMUTE_VALUES  Check the exact-copy domain for a layout plan.
% cuTENSOR expresses a permutation as identity with a floating unit scale.
% Keep signed zero, subnormals and nonfinite payloads on the interpreter.
% Inspect the IEEE exponent bits in bounded tiles, including on Octave.
yes=false;
if isa(a,'single')
    word='uint32'; exponent=uint32(hex2dec('7f800000'));
elseif isa(a,'double')
    word='uint64'; exponent=bitshift(uint64(2047),52);
else
    return
end
for start=1:32768:numel(a)
    bits=typecast(a(start:min(numel(a),start+32767)),word);
    field=bitand(bits,exponent);
    if any((field==0 & bits~=0) | field==exponent), return; end
end
yes=true;
end
