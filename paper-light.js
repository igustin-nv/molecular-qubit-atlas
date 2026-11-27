// Apply the publication renderer's diffuse light and white highlight in camera space.
// These are the shader families used by the bundled 3Dmol for meshes, spheres and bonds.
function installPaperLighting(viewerLibrary) {
  const shaders=viewerLibrary.ShaderLib;
  if(shaders.lambert.fragmentShader.includes('vec3 paperMaterial('))return;
  const material=[
    'vec3 paperMaterial(vec3 pigment, vec3 surfaceNormal) {',
    '  vec3 n = normalize(surfaceNormal);',
    '  vec3 light = normalize(vec3(-0.38,0.54,0.75));',
    '  vec3 halfway = normalize(light + vec3(0.0,0.0,1.0));',
    '  float diffuse = max(dot(n,light),0.0);',
    '  float shine = 0.14*pow(max(dot(n,halfway),0.0),38.0);',
    '  return clamp(pigment*(0.64+0.36*diffuse)+shine,0.0,1.0);',
    '}'
  ].join('\n');
  for (const name of ['lambert','lambertdouble','instanced']) {
    const shader=shaders[name];
    shader.vertexShader=shader.vertexShader.replace('gl_Position = projectionMatrix * mvPosition;',
      'vLightFront = transformedNormal;\n    gl_Position = projectionMatrix * mvPosition;');
    shader.fragmentShader=shader.fragmentShader.replace('void main()',material+'\nvoid main()')
      .replace(/gl_FragColor = gl_FragColor \* vec4\( (vColor|color), opacity \);/,
        'gl_FragColor = vec4(paperMaterial($1,vLightFront),opacity);');
  }
  for (const name of ['sphereimposter','stickimposter']) {
    const shader=shaders[name];
    shader.fragmentShader=shader.fragmentShader.replace(/void main\s*\(\s*(?:void)?\s*\)/,
      match=>material+'\n'+match);
    if(name==='sphereimposter') shader.fragmentShader=shader.fragmentShader.replace('vec3 color = vLight*vColor;','vec3 color = paperMaterial(vColor,norm);');
    else shader.fragmentShader=shader.fragmentShader.replace('color *= light;','color = paperMaterial(color,norm);');
  }
}
