#!/usr/bin/ruby
require 'webrick'
require 'open3'
require 'uri'
server = WEBrick::HTTPServer.new(BindAddress: '127.0.0.1', Port: 0, AccessLog: [])
origin = "http://127.0.0.1:#{server.config[:Port]}"
lock = Mutex.new
server.mount_proc('/') do |req,res|
  next res.status=403 unless req['host']=="127.0.0.1:#{server.config[:Port]}"
  res['Cache-Control']='no-store'
  if req.path=='/'
    res['Content-Type']='text/html; charset=utf-8'
    res.body=File.binread(File.join(__dir__,'Trail-Finder.html'))
  elsif req.path=='/field' && req.request_method=='POST' && req['origin']==origin && req['x-trail']=='1'
    query=URI.decode_www_form(req.body.to_s).to_h
    next res.status=400 unless query.keys.sort==%w[dec lat lon ra radius time] && query.values.all?{|v| v.match?(/\A[0-9a-zNEWS .:+-]{1,32}\z/)}
    url='https://projectpluto.com/cgi-bin/sat_id/sat_id3?'+URI.encode_www_form(query)
    lock.synchronize do
      body,err,status=Open3.capture3('/usr/bin/curl','-fsS','--max-time','25',url)
      res.status=status.success? ? 200 : 502
      res['Content-Type']='text/plain'
      res.body=body
      sleep 1
    end
  else
    res.status=404
  end
end
trap('INT'){server.shutdown}
puts "Trail Finder: #{origin} • Press Control-C to quit"
system('/usr/bin/open',origin) unless ARGV.include?('--test')
server.start
