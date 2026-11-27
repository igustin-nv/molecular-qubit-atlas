'use strict';
// Source files use one gzip member each. Decoding locally also works on file URLs.
function unpackAtlasText(base64) {
  const binary = atob(base64);
  const bytes = new Uint8Array(binary.length);
  for (let i=0;i<bytes.length;i++) bytes[i]=binary.charCodeAt(i);
  return new TextDecoder('utf-8').decode(pako.ungzip(bytes));
}
