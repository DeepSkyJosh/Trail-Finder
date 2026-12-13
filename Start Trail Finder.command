#!/usr/bin/ruby
require 'webrick'
require 'open3'
require 'uri'
require 'digest'
server = WEBrick::HTTPServer.new(BindAddress: '127.0.0.1', Port: 0, AccessLog: [])
origin = "http://127.0.0.1:#{server.config[:Port]}"
lock = Mutex.new
server.mount_proc('/') do |req,res|
  next res.status=403 unless req['host']=="127.0.0.1:#{server.config[:Port]}"
  res['Cache-Control']='no-store'
  if req.path=='/'
    res['Content-Type']='text/html; charset=utf-8'
    res.body=File.binread(File.join(__dir__,'Trail-Finder.html'))
  else
    res.status=404
  end
end
require 'fileutils'
require 'zlib'
require 'stringio'
require 'json'
require 'time'
CACHE=ENV.fetch('TRAIL_CACHE',File.expand_path('~/Library/Caches/TrailFinder'))
FileUtils.mkdir_p(CACHE,mode:0700)
def download(url,limit,range=nil)
  args=['/usr/bin/curl','-fsSL','--proto','=https','--max-time','90','--max-filesize',limit.to_s]
  args+=['-r',range] if range
  body,_,status=Open3.capture3(*args,url)
  raise 'Archive unavailable' unless status.success? && body.bytesize<=limit
  body.b
end
def archive(day,slot)
  folder=File.join(CACHE,day)
  FileUtils.mkdir_p(folder)
  target=File.join(folder,"%02d.gz"%slot)
  return target if File.exist?(target)
  tag="v#{day}-planes-readsb-prod-0"
  repo="https://api.github.com/repos/adsblol/globe_history_#{day[0,4]}"
  assets=JSON.parse(download("#{repo}/releases/tags/#{tag}",500000))['assets']
  parts=assets.select{|x|x['name'].start_with?(tag+'.tar.a')}.sort_by{|x|x['name']}
  tail=''.b
  total=0
  parts.reverse_each do |part|
    url=part.fetch('browser_download_url')
    raise unless url.start_with?('https://github.com/adsblol/')
    finish=part['size']
    while finish>0
      start=[finish-32000000,0].max
      total+=finish-start
      raise 'Archive scan limit reached' if total>1000000000
      path=File.join(folder,part['name'].split('.').last+start.to_s)
      unless File.exist?(path)
        block=download(url,finish-start,"#{start}-#{finish-1}")
        raise unless block.size==finish-start
        File.binwrite(path+'.tmp',block)
        File.rename(path+'.tmp',path)
      end
      bytes=File.binread(path)+tail
      offset=bytes.index("./heatmap/%02d.bin.ttf\x00"%slot)
      if offset
        size=bytes[offset+124,12].oct
        raise unless size.between?(1,64000000)&&offset+512+size<=bytes.size
        File.binwrite(target,bytes[offset+512,size])
        return target
      end
      raise 'Missing replay interval' if bytes.include?("./traces/") && total>64000000
      tail=bytes.byteslice(0,65000000)
      finish=start
    end
  end
  raise 'No replay'
end
def traffic(path,lat,lon)
  names={}
  tracks={}
  time=nil
  Zlib::GzipReader.open(path) do |stream|
    while block=stream.read(16*8192)
      block.unpack('l<*').each_slice(4) do |id,y,x,value|
        if id==0xe7f7c9d
          time=((y<<32)+(x&0xffffffff))/1000.0
          next
        end
        next unless time
        hex=id&0xffffff
        if y>=1073741824
          name=[x,value].pack('l<2').delete("\x00").strip
          names[hex]=name if name.match?(/\A[A-Z0-9 -]{2,8}\z/)
        elsif (y/1e6-lat).abs<1.5 && ((x/1e6-lon)*Math.cos(lat*Math::PI/180)).abs<1.5
          altitude=value&65535
          next unless altitude.between?(1,2500)
          (tracks[hex]||=[])<<[time,y/1e6,x/1e6,altitude*7.62]
        end
      end
    end
  end
  tracks.map{|hex,points| ["%06x"%hex,names[hex],points]}
end
server.mount_proc('/profile') do |req,res|
  next res.status=403 unless req['host']=="127.0.0.1:#{server.config[:Port]}" && req.request_method=='POST' && req['origin']==origin && req['x-trail']=='1'
  res['Cache-Control']='no-store'
  res['Content-Type']='application/json'
  file=File.join(CACHE,'observatory.json')
  begin
    lock.synchronize do
      case req.body
      when 'forget'
        FileUtils.rm_f(file)
      when 'read'
      else
        p=JSON.parse(req.body)
        raise unless p.keys.sort==%w[height lat lon] && p.values.all?{|v| Numeric===v} && p['lat'].abs<=90 && p['lon'].abs<=180 && p['height'].between?(-500,10000)
        File.open(file,'w',0600){|f| f.write(JSON.generate(p))}
      end
      res.body=File.exist?(file) ? File.read(file) : 'null'
    end
  rescue StandardError
    res.status=400
  end
end
catalog_locks=Hash.new{|map,key| map[key]=Mutex.new}
server.mount_proc('/catalog') do |req,res|
  next res.status=403 unless req['host']=="127.0.0.1:#{server.config[:Port]}" && req.request_method=='POST' && req['origin']==origin && req['x-trail']=='1'
  day=req.body.to_s
  next res.status=400 unless day.match?(/\A\d{4}-\d\d-\d\d\z/) && Date.valid_date?(*day.split('-').map(&:to_i))
  begin
    res['Content-Type']='text/plain'
    lock.synchronize{catalog_locks[day]}.synchronize do
      path=File.join(CACHE,day+'.tle')
      if File.exist?(path) && (File.mtime(path).utc.strftime('%F')>day || File.mtime(path)>Time.now-21600)
        res.body=File.binread(path)
      else
        repo='caelo-works/tle-mirror'
        list=JSON.parse(download("https://api.github.com/repos/#{repo}/commits?path=tle/catalog.tle&until=#{day}T23:59:59Z&per_page=1",1000000))
        sha=list.first.fetch('sha')
        raise unless sha.match?(/\A[a-f0-9]{40}\z/) && (Time.iso8601(day+'T23:59:59Z')-Time.iso8601(list.first.dig('commit','committer','date'))).between?(0,604800)
        base="https://raw.githubusercontent.com/#{repo}/#{sha}/tle"
        hash=download(base+'/SHA256SUMS',100000)[/^([a-f0-9]{64})\s+\*?catalog\.tle\s*$/,1]
        data=download(base+'/catalog.tle',32000000)
        raise unless hash && Digest::SHA256.hexdigest(data)==hash && data.match?(/^1 /)
        File.binwrite(path+'.part',data)
        File.rename(path+'.part',path)
        res.body=data
      end
    end
  rescue StandardError
    res.status=503
    res.body='Catalog unavailable'
  end
end
flight_lock=Mutex.new
server.mount_proc('/air') do |req,res|
  next res.status=403 unless req['host']=="127.0.0.1:#{server.config[:Port]}" && req.request_method=='POST' && req['origin']==origin && req['x-trail']=='1'
  begin
    params=JSON.parse(req.body)
    date=Time.at(Integer(params.fetch('slot'))*1800).utc
    lat,lon=Float(params.fetch('lat')),Float(params.fetch('lon'))
    raise unless date.year.between?(2023,Time.now.year)&&lat.abs<=90&&lon.abs<=180
    path=flight_lock.synchronize{archive(date.strftime('%Y.%m.%d'),date.hour*2+date.min/30)}
    res['Content-Type']='application/json'
    res.body=JSON.generate(traffic(path,lat,lon))
  rescue StandardError=>e
    warn e.message
    res.status=503
    res.body='Flight data unavailable'
  end
end

trap('INT'){server.shutdown}
puts "Trail Finder: #{origin} • Press Control-C to quit"
system('/usr/bin/open',origin) unless ARGV.include?('--test')
server.start
